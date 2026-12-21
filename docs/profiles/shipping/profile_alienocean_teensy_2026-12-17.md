# AlienOcean on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 34 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh AlienOcean profile 34 32` |

Raw capture `build/prof/sweep-f0b565473/alienocean_ship.log`. Raw log mtime 2026-12-17 19:50, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `2304ac7f8eb942210d4c78e634f911c324c17ff7079c561f4e2e3201c2ef02d3` |
| Profile ELF | `d83da28b994287ac0e31aea91abb18c41f75dce65274126c236c6649b65036a8` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:109600, data:153568, headers:8192   free for files:1760256 / RAM1: variables:314208, code:31464, padding:1304   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 129–160, the root measured 529,202,964 cycles at 600 MHz against 882,005 µs of measured wall time. The difference was 0.07 ppm.

## Frame cadence

**Live peak 29.661 ms at frame 433**. Render averaged 27.567 ms with 0 spills over 464 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 53.845 ms to render and 53.847 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 30 s slot (240 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 28.400379 s and 30.399657 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–465. The full playlist handoff was outside the standalone measurement. Frames 466–480 sit inside the completion uncertainty. They peaked at 29.495 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 29.661, spilled 🟢 0/464 (0.00%).

README setup frame 1: 53.845 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 417–448)

```text
frame                             27.765 ms  16.6592 Mcyc 100.0% x1
  pov_preserve_half               141.16 us    84.70 kcyc   0.5% x1
  fx_shader_draw                  24.810 ms  14.8861 Mcyc  89.4% x1
    fx_prepare_column             663.13 us   397.88 kcyc   2.4% x144
  fx_palette_base_bake            880.76 us   528.46 kcyc   3.2% x1
    fx_palette_rgb_bake           754.78 us   452.87 kcyc   2.7% x1
  fx_prepare_frame                497.58 us   298.55 kcyc   1.8% x1
  fx_advance                       1.086 ms   651.84 kcyc   3.9% x1
    palette_cycle_step             1.049 ms   629.49 kcyc   3.8% x1
  fx_timeline_step                 74.82 us    44.89 kcyc   0.3% x1
  canvas_clear                     89.98 us    53.99 kcyc   0.3% x1
  canvas_buffer_wait                0.31 us     0.19 kcyc   0.0% x1
```

Wall min/mean/max was 26.162/27.765/29.661 ms.
Render peaked at 29.661 ms and averaged 27.765 ms.
The `fx_shader_draw` scope averaged 24.810 ms per draw.

### Mid-show readout (frames 225–256)

```text
frame                             27.551 ms  16.5307 Mcyc 100.0% x1
  pov_preserve_half               142.53 us    85.52 kcyc   0.5% x1
  fx_shader_draw                  24.789 ms  14.8736 Mcyc  90.0% x1
    fx_prepare_column             661.33 us   396.80 kcyc   2.4% x144
  fx_palette_base_bake            745.69 us   447.41 kcyc   2.7% x1
    fx_palette_rgb_bake           628.11 us   376.86 kcyc   2.3% x1
  fx_prepare_frame                475.95 us   285.57 kcyc   1.7% x1
  fx_advance                       1.074 ms   644.69 kcyc   3.9% x1
    palette_cycle_step             1.042 ms   624.92 kcyc   3.8% x1
  fx_timeline_step                 68.26 us    40.96 kcyc   0.2% x1
  canvas_clear                     88.74 us    53.25 kcyc   0.3% x1
  canvas_buffer_wait                0.19 us     0.11 kcyc   0.0% x1
```

Wall min/mean/max was 26.236/27.551/28.884 ms.
Render peaked at 28.884 ms and averaged 27.551 ms.
The `fx_shader_draw` scope averaged 24.789 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 26.000620 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.496 / 1.770 / 26.476 us   3.26%
  isr_pack            2304.0/s 4.535 / 7.687 / 10.750 us   1.77%
  isr_dma_submit      2304.0/s 0.580 / 0.935 / 9.483 us   0.22%
```

The inclusive wake share leaves about 60.46 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 24.828 ms per draw (90.03% of root cycles).
2. `fx_advance` averaged 1.056 ms per draw (3.83% of root cycles).
3. `palette_cycle_step` averaged 1.022 ms per draw (3.71% of root cycles).
4. `fx_palette_base_bake` averaged 0.743 ms per draw (2.69% of root cycles).
5. `fx_prepare_column` averaged 0.663 ms per draw (2.41% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/alienocean_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
