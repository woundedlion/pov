# AlienBrain on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 243 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh AlienBrain profile 243 16` |

Raw capture `build/prof/sweep-f0b565473/alienbrain_ship.log`. Raw log mtime 2026-12-17 20:02, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `dd81e667dfeb65cc373f874a93b7f2343e0b1a49b35b965188cb069aa6c5e883` |
| Profile ELF | `2d8c63a71cd85a205ecd7117ad90ef06f81b49e3256dd63736e08e335edc56cf` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:111832, data:153824, headers:8776   free for files:1757184 / RAM1: variables:314208, code:31528, padding:1240   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 1,969–1,984, the root measured 318,477,498 cycles at 600 MHz against 530,797 µs of measured wall time. The difference was 2.20 ppm.

## Frame cadence

**Live peak 38.074 ms at frame 2,042** during alien-brain-3. Render averaged 31.055 ms with 0 spills over 3,826 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 60.255 ms to render and 60.256 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 240 s slot (1,920 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 239.403128 s and 240.403390 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–3,827. The full playlist handoff was outside the standalone measurement. Frames 3,828–3,840 sit inside the completion uncertainty. They peaked at 36.096 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 38.074 (4), spilled 🟢 0/3826 (0.00%).

README setup frame 1: 60.255 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 2,033–2,048)

```text
frame                             33.201 ms  19.9208 Mcyc 100.0% x1
  pov_preserve_half               140.40 us    84.24 kcyc   0.4% x1
  fx_shader_draw                  29.090 ms  17.4539 Mcyc  87.6% x1
    fx_prepare_column             937.26 us   562.36 kcyc   2.8% x144
  fx_palette_base_bake             1.684 ms   1.0106 Mcyc   5.1% x1
    fx_palette_rgb_bake            1.549 ms   929.44 kcyc   4.7% x1
  fx_prepare_frame                691.66 us   414.99 kcyc   2.1% x1
  fx_advance                       1.070 ms   641.78 kcyc   3.2% x1
    palette_cycle_step            998.32 us   598.99 kcyc   3.0% x1
  fx_timeline_step                187.16 us   112.30 kcyc   0.6% x1
  canvas_clear                     92.24 us    55.35 kcyc   0.3% x1
  canvas_buffer_wait                2.04 us     1.23 kcyc   0.0% x1
```

Wall min/mean/max was 30.761/33.201/38.075 ms.
Render peaked at 38.074 ms and averaged 33.200 ms.
The `fx_shader_draw` scope averaged 29.090 ms per draw.

### Readout crossing a preset change (frames 1,665–1,680)

```text
frame                             30.770 ms  18.4620 Mcyc 100.0% x1
  pov_preserve_half               143.36 us    86.01 kcyc   0.5% x1
  fx_shader_draw                  27.664 ms  16.5983 Mcyc  89.9% x1
    fx_prepare_column             616.12 us   369.67 kcyc   2.0% x144
  fx_palette_base_bake            907.84 us   544.70 kcyc   3.0% x1
    fx_palette_rgb_bake           769.61 us   461.77 kcyc   2.5% x1
  fx_prepare_frame                576.97 us   346.18 kcyc   1.9% x1
  fx_advance                       1.061 ms   636.74 kcyc   3.4% x1
    palette_cycle_step            992.52 us   595.51 kcyc   3.2% x1
  fx_timeline_step                 92.39 us    55.44 kcyc   0.3% x1
  canvas_clear                     91.04 us    54.63 kcyc   0.3% x1
  canvas_buffer_wait                1.30 us     0.78 kcyc   0.0% x1
```

Wall min/mean/max was 28.591/30.769/32.901 ms.
Render peaked at 32.901 ms and averaged 30.769 ms.
The `fx_shader_draw` scope averaged 27.664 ms per draw.

### Per-preset table

Means use complete single-owner readouts away from the first and last readout of longer ownership intervals. The stream records ownership changes. When it lacks separate transition or construction markers, interior means describe the observed preset or morph and can include residual transition work. Peaks and spills retain every live draw.

| Preset or mode | Windows | V/E/F/I | `fx_shader_draw` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| alien-brain-4 | 64 | — | 28.196 | — | 36.991 (3,755) | 0/1070 | 16 |
| alien-brain | 34 | — | 27.955 | — | 37.391 (381) | 0/598 | 16 |
| alien-brain-2 | 64 | — | 27.652 | — | 37.511 (910) | 0/1079 | 16 |
| alien-brain-3 | 65 | — | 27.017 | — | 38.074 (2,042) | 0/1079 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 238.000445 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.491 / 1.714 / 28.663 us   3.16%
  isr_pack            2304.0/s 5.665 / 7.150 / 15.088 us   1.65%
  isr_dma_submit      2304.0/s 0.580 / 0.937 / 11.616 us   0.22%
```

The inclusive wake share leaves about 60.53 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 27.649 ms per draw (89.03% of root cycles).
2. `fx_palette_base_bake` averaged 1.158 ms per draw (3.73% of root cycles).
3. `fx_advance` averaged 1.064 ms per draw (3.43% of root cycles).
4. `fx_palette_rgb_bake` averaged 1.021 ms per draw (3.29% of root cycles).
5. `palette_cycle_step` averaged 0.999 ms per draw (3.22% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/alienbrain_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
