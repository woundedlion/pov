# ShapeShifter on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 272 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh ShapeShifter profile 272 16` |

Raw capture `build/prof/sweep-f0b565473/shapeshifter_ship.log`. Raw log mtime 2026-12-17 20:02, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `35021e5ae342b3a86c77b1201b916477c98db59ece8ebb8f820df5b04bbe1e95` |
| Profile ELF | `2ae373107fc2cb59e2ae1215618b307f9bac0fea68e261db74585cddd238c9aa` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:195592, data:153360, headers:8424   free for files:1674240 / RAM1: variables:314048, code:41080, padding:24456   free for local variables:144704 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 3,553–3,568, the root measured 531,777,338 cycles at 600 MHz against 886,298 µs of measured wall time. The difference was 2.75 ppm.

## Frame cadence

**Live peak 57.946 ms at frame 3,558** during preset 8. Render averaged 36.387 ms with 0 spills over 4,291 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 78.891 ms to render and 78.896 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 269 s slot (2,152 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 268.407800 s and 269.375057 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–4,292. The full playlist handoff was outside the standalone measurement. Frames 4,293–4,304 sit inside the completion uncertainty. They peaked at 36.222 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 57.946 (9), spilled 🟢 0/4291 (0.00%).

README setup frame 1: 78.891 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 3,553–3,568)

```text
frame                             55.393 ms  33.2361 Mcyc 100.0% x1
  pov_preserve_half               134.64 us    80.79 kcyc   0.2% x1
  ss_draw_all                     55.057 ms  33.0340 Mcyc  99.4% x1
  ss_timeline_step                 57.58 us    34.55 kcyc   0.1% x1
  ss_buffer_wait                  122.84 us    73.70 kcyc   0.2% x1
    canvas_clear                   87.87 us    52.72 kcyc   0.2% x1
    canvas_buffer_wait              1.02 us     0.61 kcyc   0.0% x1
```

Wall min/mean/max was 50.722/55.393/57.947 ms.
Render peaked at 57.946 ms and averaged 55.393 ms.
The `ss_draw_all` scope averaged 55.057 ms per draw.

### Readout crossing a preset change (frames 3,345–3,360)

```text
frame                             44.279 ms  26.5677 Mcyc 100.0% x1
  pov_preserve_half               140.98 us    84.59 kcyc   0.3% x1
  ss_draw_all                     43.931 ms  26.3588 Mcyc  99.2% x1
  ss_timeline_step                 67.21 us    40.32 kcyc   0.2% x1
  ss_buffer_wait                  121.30 us    72.78 kcyc   0.3% x1
    canvas_clear                   87.68 us    52.61 kcyc   0.2% x1
    canvas_buffer_wait              1.04 us     0.62 kcyc   0.0% x1
```

Wall min/mean/max was 0.400/44.279/53.062 ms.
Render peaked at 53.061 ms and averaged 44.278 ms.
The `ss_draw_all` scope averaged 43.931 ms per draw.

### Per-preset table

Means use complete single-owner readouts away from the first and last readout of longer ownership intervals. The stream records ownership changes. When it lacks separate transition or construction markers, interior means describe the observed preset or morph and can include residual transition work. Peaks and spills retain every live draw.

| Preset or mode | Windows | V/E/F/I | `ss_draw_all` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| preset 8 | 27 | — | 46.043 | — | 57.946 (3,558) | 0/479 | 16 |
| preset 7 | 27 | — | 45.653 | — | 55.282 (3,143) | 0/479 | 16 |
| preset 1 | 26 | — | 45.145 | — | 54.128 (436) | 0/470 | 16 |
| preset 4 | 27 | — | 40.819 | — | 44.456 (1,845) | 0/479 | 16 |
| preset 6 | 27 | — | 39.691 | — | 46.526 (2,736) | 0/479 | 16 |
| preset 9 | 27 | — | 33.363 | — | 36.135 (3,860) | 0/468 | 16 |
| preset 5 | 27 | — | 27.564 | — | 36.730 (2,116) | 0/479 | 16 |
| preset 2 | 27 | — | 23.690 | — | 30.461 (666) | 0/479 | 16 |
| preset 3 | 27 | — | 22.547 | — | 29.526 (1,150) | 0/479 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 266.992841 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.551 / 1.706 / 28.678 us   3.15%
  isr_pack            2304.0/s 4.535 / 6.733 / 18.111 us   1.55%
  isr_dma_submit      2304.0/s 0.575 / 0.933 / 13.533 us   0.21%
```

The inclusive wake share leaves about 60.53 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `ss_draw_all` averaged 35.997 ms per draw (98.97% of root cycles).
2. `ss_surface_knots` averaged 0.826 ms per draw (2.27% of root cycles).
3. `ss_surface_mask` averaged 0.543 ms per draw (1.49% of root cycles).
4. `pov_preserve_half` averaged 0.139 ms per draw (0.38% of root cycles).
5. `canvas_clear` averaged 0.090 ms per draw (0.25% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/shapeshifter_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
