# AlienCore on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh AlienCore profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/aliencore_ship.log`. Raw log mtime 2026-12-17 19:44, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `755050fee87ac5ae536da1f933f3c94e9e053c2f0108965999967de335f3592d` |
| Profile ELF | `7b537a204f3680f05988182cd265cb95f03d989da98d9a29a513ab64888e0c59` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:109928, data:153564, headers:8892   free for files:1759232 / RAM1: variables:314208, code:31336, padding:1432   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 897–928, the root measured 444,556,368 cycles at 600 MHz against 740,926 µs of measured wall time. The difference was 1.73 ppm.

## Frame cadence

**Live peak 26.557 ms at frame 389**. Render averaged 21.540 ms with 0 spills over 940 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 41.373 ms to render and 41.375 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.399800 s and 60.396291 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–941. The full playlist handoff was outside the standalone measurement. Frames 942–960 sit inside the completion uncertainty. They peaked at 25.932 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 26.557, spilled 🟢 0/940 (0.00%).

README setup frame 1: 41.373 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 385–416)

```text
frame                             22.037 ms  13.2221 Mcyc 100.0% x1
  pov_preserve_half               150.13 us    90.08 kcyc   0.7% x1
  fx_shader_draw                  18.961 ms  11.3767 Mcyc  86.0% x1
    fx_prepare_column             666.89 us   400.13 kcyc   3.0% x144
  fx_palette_base_bake             1.526 ms   915.35 kcyc   6.9% x1
    fx_palette_rgb_bake            1.406 ms   843.65 kcyc   6.4% x1
  fx_prepare_frame                 43.10 us    25.86 kcyc   0.2% x1
  fx_advance                       1.064 ms   638.44 kcyc   4.8% x1
    palette_cycle_step             1.038 ms   622.55 kcyc   4.7% x1
  fx_timeline_step                 65.23 us    39.14 kcyc   0.3% x1
  canvas_clear                     97.77 us    58.66 kcyc   0.4% x1
  canvas_buffer_wait                1.69 us     1.02 kcyc   0.0% x1
```

Wall min/mean/max was 20.426/22.036/26.559 ms.
Render peaked at 26.557 ms and averaged 22.035 ms.
The `fx_shader_draw` scope averaged 18.961 ms per draw.

### Mid-show readout (frames 481–512)

```text
frame                             21.370 ms  12.8222 Mcyc 100.0% x1
  pov_preserve_half               148.19 us    88.91 kcyc   0.7% x1
  fx_shader_draw                  18.758 ms  11.2546 Mcyc  87.8% x1
    fx_prepare_column             664.05 us   398.43 kcyc   3.1% x144
  fx_palette_base_bake             1.070 ms   641.82 kcyc   5.0% x1
    fx_palette_rgb_bake           949.77 us   569.86 kcyc   4.4% x1
  fx_prepare_frame                 45.71 us    27.42 kcyc   0.2% x1
  fx_advance                       1.060 ms   635.79 kcyc   5.0% x1
    palette_cycle_step             1.033 ms   619.92 kcyc   4.8% x1
  fx_timeline_step                 67.29 us    40.37 kcyc   0.3% x1
  canvas_clear                     95.85 us    57.51 kcyc   0.4% x1
  canvas_buffer_wait                1.76 us     1.06 kcyc   0.0% x1
```

Wall min/mean/max was 19.853/21.370/22.689 ms.
Render peaked at 22.687 ms and averaged 21.369 ms.
The `fx_shader_draw` scope averaged 18.758 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.005972 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.496 / 1.766 / 28.290 us   3.25%
  isr_pack            2304.0/s 6.763 / 7.676 / 10.813 us   1.77%
  isr_dma_submit      2304.0/s 0.583 / 0.934 / 10.220 us   0.22%
```

The inclusive wake share leaves about 60.47 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 18.872 ms per draw (87.60% of root cycles).
2. `fx_palette_base_bake` averaged 1.134 ms per draw (5.26% of root cycles).
3. `fx_advance` averaged 1.055 ms per draw (4.90% of root cycles).
4. `palette_cycle_step` averaged 1.029 ms per draw (4.78% of root cycles).
5. `fx_palette_rgb_bake` averaged 1.013 ms per draw (4.70% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/aliencore_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
