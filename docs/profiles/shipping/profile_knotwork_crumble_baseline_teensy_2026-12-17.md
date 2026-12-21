# Knotwork on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

This baseline records the 198-second show with Collapse, Crumble and Melt.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 201 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Knotwork profile 201 16` |

Raw capture `build/prof/sweep-f0b565473/knotwork_ship.log`. Raw log mtime 2026-12-17 19:32, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `4766a2534338e184aca96db2a3456c3cd0163a7b1970f6214b06bbabbe500f1b` |
| Profile ELF | `82f037de991cfe5624cf7cf4f831492dc22a1a766deac2e911afebf2b4d6afd5` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:198104, data:199288, headers:9136   free for files:1625088 / RAM1: variables:314400, code:23768, padding:9000   free for local variables:177120 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 2,273–2,288, the root measured 725,524,185 cycles at 600 MHz against 1,209,208 µs of measured wall time. The difference was 0.85 ppm.

## Frame cadence

**Live peak 106.482 ms at frame 2,340** during Crumble (woven-trunccubo-lobed → woven-icosa-lobed). Render averaged 41.459 ms with 72 spills over 3,159 confirmed live draws. Held-preset render peaked at 61.563 ms with 0 spills over 2,628 draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 73.160 ms to render and 73.162 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 198 s slot (1,584 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 197.426688 s and 198.503466 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–3,160. The full playlist handoff was outside the standalone measurement. Frames 3,161–3,162 sit inside the completion uncertainty. They peaked at 67.832 ms and had 2 spills. The later acquisition tail is outside the report.

README cells: peak 🔴 106.482 (5)<br>🟢 55.802 (6), spilled 🔴 72/1529 (4.71%)<br>🟢 0/1630 (0.00%).

README setup frame 1: 73.160 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 2,337–2,352)

```text
frame                             78.936 ms  47.3613 Mcyc 100.0% x1
  fx_shader_draw                  65.026 ms  39.0153 Mcyc  82.4% x0.75
    fx_prepare_column              2.919 ms   1.7514 Mcyc   3.7% x108
  pov_preserve_half               136.68 us    82.01 kcyc   0.2% x1
  fx_shader_draw                  11.708 ms   7.0247 Mcyc  14.8% x0.25
    fx_prepare_column             802.34 us   481.40 kcyc   1.0% x36
  fx_prepare_frame                  7.07 us     4.24 kcyc   0.0% x1
  fx_advance                       1.666 ms   999.56 kcyc   2.1% x1
    palette_cycle_step             1.573 ms   943.63 kcyc   2.0% x1
  fx_timeline_step                 66.22 us    39.73 kcyc   0.1% x1
  canvas_clear                    104.76 us    62.85 kcyc   0.1% x1
  canvas_buffer_wait                3.99 us     2.39 kcyc   0.0% x1
fx_source_store                    12.30 us     7.38 kcyc   0.0% x1
```

Wall min/mean/max was 44.913/78.935/106.485 ms.
Render peaked at 106.482 ms and averaged 78.932 ms.
The `fx_shader_draw` scope averaged 76.733 ms per draw.

### Readout overlapping Collapse (frames 2,017–2,032)

```text
frame                             42.234 ms  25.3405 Mcyc 100.0% x1
  pov_preserve_half               137.10 us    82.26 kcyc   0.3% x1
  fx_shader_draw                  38.080 ms  22.8479 Mcyc  90.2% x0.938
    fx_prepare_column              3.631 ms   2.1785 Mcyc   8.6% x135
  fx_prepare_frame                  6.70 us     4.02 kcyc   0.0% x1
  fx_advance                       2.265 ms   1.3588 Mcyc   5.4% x1
    palette_cycle_step             2.023 ms   1.2138 Mcyc   4.8% x1
  fx_timeline_step                 51.70 us    31.02 kcyc   0.1% x1
  canvas_clear                     89.84 us    53.90 kcyc   0.2% x1
  canvas_buffer_wait                2.46 us     1.48 kcyc   0.0% x1
fx_source_store                    1.406 ms   843.38 kcyc   3.3% x1
```

Wall min/mean/max was 18.176/42.234/61.342 ms.
Render peaked at 61.340 ms and averaged 42.232 ms.
The `fx_shader_draw` scope averaged 38.080 ms per draw.

### Crumble transition (frames 545–560)

```text
frame                             54.253 ms  32.5520 Mcyc 100.0% x1
  fx_shader_draw                  51.542 ms  30.9251 Mcyc  95.0% x1
    fx_prepare_column              3.156 ms   1.8938 Mcyc   5.8% x144
  pov_preserve_half               133.46 us    80.08 kcyc   0.2% x1
  fx_prepare_frame                  6.55 us     3.93 kcyc   0.0% x1
  fx_advance                       2.162 ms   1.2973 Mcyc   4.0% x1
    palette_cycle_step             2.069 ms   1.2415 Mcyc   3.8% x1
  fx_timeline_step                 68.10 us    40.86 kcyc   0.1% x1
  canvas_clear                     88.22 us    52.93 kcyc   0.2% x1
  canvas_buffer_wait                2.78 us     1.67 kcyc   0.0% x1
fx_source_store                    13.06 us     7.84 kcyc   0.0% x1
```

Wall min/mean/max was 16.271/54.253/98.775 ms.
Render peaked at 98.773 ms and averaged 54.251 ms.
The `fx_shader_draw` scope averaged 51.542 ms per draw.

### Melt transition (frames 2,593–2,608)

```text
frame                             46.660 ms  27.9958 Mcyc 100.0% x1
  fx_shader_draw                  46.226 ms  27.7355 Mcyc  99.1% x1
    fx_prepare_column              4.090 ms   2.4537 Mcyc   8.8% x144
  pov_preserve_half               137.27 us    82.36 kcyc   0.3% x1
  canvas_clear                     90.27 us    54.16 kcyc   0.2% x1
  canvas_buffer_wait                2.33 us     1.40 kcyc   0.0% x1
```

Wall min/mean/max was 38.865/46.659/52.614 ms.
Render peaked at 52.612 ms and averaged 46.658 ms.
The `fx_shader_draw` scope averaged 46.226 ms per draw.

### Per-preset table

Hold means exclude every authored departure in the slot. Peak and spill buckets retain all draws and assign each to the installed preset.

| Preset or mode | Windows | V/E/F/I | `fx_shader_draw` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| woven-trunccubo-lobed | 14 | — | 53.405 | 61.563 | 80.591 (2,283) | 22/286 | 8 |
| woven-trunccubo-triskele | 14 | — | 49.481 | 53.999 | 53.999 (3,108) | 0/248 | 16 |
| dodeca-gothic | 14 | — | 44.865 | 49.148 | 104.601 (561) | 16/319 | 8 |
| woven-icosa-lobed | 14 | — | 44.830 | 53.010 | 106.482 (2,340) | 16/319 | 8 |
| woven-icosa-triskele | 14 | — | 42.416 | 48.932 | 50.733 (2,662) | 0/284 | 16 |
| woven-snub-gothic | 14 | — | 40.095 | 44.590 | 49.579 (1,774) | 0/284 | 16 |
| icosa-gothic | 13 | — | 38.845 | 40.635 | 40.635 (71) | 0/244 | 16 |
| trunctet-roundover | 14 | — | 38.100 | 42.692 | 63.871 (506) | 7/286 | 8 |
| dodeca-baroque | 14 | — | 35.150 | 37.485 | 87.179 (1,451) | 11/319 | 8 |
| icosidodec-gothic | 14 | — | 31.255 | 36.070 | 55.802 (1,395) | 0/286 | 16 |
| truncoct-girih | 14 | — | 29.942 | 35.659 | 39.327 (888) | 0/284 | 16 |

### Authored departures

Knotwork holds each preset for 240 authored draws and alternates 12-frame Collapse, 80-frame Crumble and 80-frame Melt. Preset adoption markers confirm the transition schedule.

| Departure | Presets | Live frames | Peak ms (frame) | Spilled |
|---|---|---:|---:|---:|
| Collapse | icosa-gothic → trunctet-roundover | 240–251 | 42.546 (251) | 0/12 |
| Crumble | trunctet-roundover → dodeca-gothic | 491–570 | 104.601 (561) | 23/80 |
| Melt | dodeca-gothic → truncoct-girih | 810–889 | 50.995 (814) | 0/80 |
| Collapse | truncoct-girih → icosidodec-gothic | 1,129–1,140 | 34.870 (1,140) | 0/12 |
| Crumble | icosidodec-gothic → dodeca-baroque | 1,380–1,459 | 87.179 (1,451) | 11/80 |
| Melt | dodeca-baroque → woven-snub-gothic | 1,699–1,778 | 49.579 (1,774) | 0/80 |
| Collapse | woven-snub-gothic → woven-trunccubo-lobed | 2,018–2,029 | 61.340 (2,029) | 0/12 |
| Crumble | woven-trunccubo-lobed → woven-icosa-lobed | 2,269–2,348 | 106.482 (2,340) | 38/80 |
| Melt | woven-icosa-lobed → woven-icosa-triskele | 2,588–2,667 | 52.612 (2,593) | 0/80 |
| Collapse | woven-icosa-triskele → woven-trunccubo-triskele | 2,907–2,918 | 52.599 (2,918) | 0/12 |
| Crumble | woven-trunccubo-triskele → icosa-gothic | 3,158–3,160 | 52.164 (3,158) | 0/3 |

### December 15 held-preset baseline

The previous shipping capture used the 135-second, six-preset slot on COM3 from revision
`749e44435`. Its held peak was 45.401 ms on Dodeca Gothic, with zero live spills. Its raw
capture SHA-256 is `db3beaa897009f5ed15b7c5c2fc8a9cb8496e4869dca115506a6657a14ef20b2`.

| Preset present in both captures | December 15 held peak ms | December 17 held peak ms | Change ms |
|---|---:|---:|---:|
| Icosa Gothic | 43.018 | 40.635 | −2.383 |
| Dodeca Gothic | 45.401 | 49.148 | +3.747 |
| TruncOct Girih | 33.482 | 35.659 | +2.177 |
| Icosidodec Gothic | 41.281 | 36.070 | −5.211 |
| Dodeca Baroque | 35.871 | 37.485 | +1.614 |

The 61.563 ms held peak in the new slot came from woven-trunccubo-lobed, which was
outside the December 15 capture. TruncOct Islamic in the earlier slot has been replaced
by TruncTet Roundover. These are observed held peaks across two source revisions and
different authored schedules. The comparison cannot isolate a single code change.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 196.012741 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.548 / 1.618 / 29.558 us   2.98%
  isr_pack            2304.0/s 4.535 / 6.392 / 20.963 us   1.47%
  isr_dma_submit      2304.0/s 0.578 / 0.946 / 13.911 us   0.22%
```

The inclusive wake share leaves about 60.64 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 39.607 ms per draw (95.57% of root cycles).
2. `fx_prepare_column` averaged 3.061 ms per draw (7.39% of root cycles).
3. `fx_advance` averaged 1.362 ms per draw (3.29% of root cycles).
4. `palette_cycle_step` averaged 1.274 ms per draw (3.07% of root cycles).
5. `pov_preserve_half` averaged 0.139 ms per draw (0.34% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/knotwork_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
