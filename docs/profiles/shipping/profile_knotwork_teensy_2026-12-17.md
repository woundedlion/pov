# Knotwork on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `5b38d63160c8d699d61707ecfa078b9350c39e73` |
| Method | DWT cycle counters, 16 draws per readout, 176 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Knotwork profile 176 16` |

Raw capture `build/prof/knotwork-collapse-5b38d6316/knotwork_ship.log`. Raw log mtime 2026-12-17 20:10, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `850da2756d24959c009ddd52299f7f55783e88514a17c833b14dfd1a21097f27` |
| Profile ELF | `25397b8644fadbc4fff4c3b2474143bb0585d04d4f33510b73f8bef51f3b5161` |
| Phantasm ELF | `7a8f10441691cb53b397ab340de214b884c29633be38c216874c75845e67104f` |

Profile image memory in bytes is `FLASH: code:186168, data:195420, headers:8556   free for files:1641472 / RAM1: variables:314176, code:20840, padding:11928   free for local variables:177344 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1343632, data:451480, headers:9152   free for files:227352 / RAM1: variables:313760, code:183880, padding:12728   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 1,777–1,792, the root measured 497,692,855 cycles at 600 MHz against 829,486 µs of measured wall time. The difference was 2.52 ppm.

## Frame cadence

**Live peak 54.693 ms at frame 1,781** during woven-trunccubo-lobed. Render averaged 37.989 ms with 0 spills over 2,753 confirmed live draws. Held-preset render peaked at 54.693 ms with 0 spills over 2,628 draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 71.674 ms to render and 71.674 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 173 s slot (1,384 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 172.416147 s and 173.411627 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–2,754. The full playlist handoff was outside the standalone measurement. Frames 2,755–2,768 sit inside the completion uncertainty. They peaked at 39.008 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 54.693 (11), spilled 🟢 0/2753 (0.00%).

README setup frame 1: 71.674 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 1,777–1,792)

```text
frame                             51.843 ms  31.1058 Mcyc 100.0% x1
  pov_preserve_half               136.17 us    81.70 kcyc   0.3% x1
  fx_shader_draw                  49.841 ms  29.9045 Mcyc  96.1% x1
    fx_prepare_column              1.308 ms   784.76 kcyc   2.5% x144
  fx_prepare_frame                  4.15 us     2.49 kcyc   0.0% x1
  fx_advance                       1.621 ms   972.69 kcyc   3.1% x1
    palette_cycle_step             1.531 ms   918.60 kcyc   3.0% x1
  fx_timeline_step                 11.68 us     7.01 kcyc   0.0% x1
  canvas_clear                     96.60 us    57.96 kcyc   0.2% x1
  canvas_buffer_wait                1.08 us     0.65 kcyc   0.0% x1
fx_source_store                     6.42 us     3.85 kcyc   0.0% x1
```

Wall min/mean/max was 48.884/51.842/54.693 ms.
Render peaked at 54.693 ms and averaged 51.842 ms.
The `fx_shader_draw` scope averaged 49.841 ms per draw.

### Readout overlapping Collapse (frames 1,985–2,000)

```text
frame                             47.256 ms  28.3534 Mcyc 100.0% x1
  pov_preserve_half               136.41 us    81.84 kcyc   0.3% x1
  fx_shader_draw                  45.258 ms  27.1545 Mcyc  95.8% x1
    fx_prepare_column              1.261 ms   756.49 kcyc   2.7% x144
  fx_prepare_frame                  3.83 us     2.30 kcyc   0.0% x1
  fx_advance                       1.596 ms   957.33 kcyc   3.4% x1
    palette_cycle_step             1.505 ms   903.12 kcyc   3.2% x1
  fx_timeline_step                 17.83 us    10.70 kcyc   0.0% x1
  canvas_clear                     96.18 us    57.71 kcyc   0.2% x1
  canvas_buffer_wait                0.97 us     0.58 kcyc   0.0% x1
fx_source_store                     6.62 us     3.97 kcyc   0.0% x1
```

Wall min/mean/max was 35.886/47.255/50.930 ms.
Render peaked at 50.928 ms and averaged 47.255 ms.
The `fx_shader_draw` scope averaged 45.258 ms per draw.

### Per-preset table

Hold means exclude every authored departure in the slot. Peak and spill buckets retain all draws and assign each to the installed preset.

| Preset or mode | Windows | V/E/F/I | `fx_shader_draw` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| woven-trunccubo-lobed | 14 | — | 47.075 | 54.693 | 54.693 (1,781) | 0/251 | 16 |
| woven-trunccubo-triskele | 14 | — | 42.901 | 47.566 | 47.566 (2,538) | 0/250 | 16 |
| woven-icosa-lobed | 14 | — | 40.446 | 46.637 | 46.637 (2,139) | 0/251 | 16 |
| dodeca-gothic | 14 | — | 40.231 | 44.129 | 44.129 (653) | 0/251 | 16 |
| woven-icosa-triskele | 14 | — | 38.293 | 43.554 | 43.554 (2,436) | 0/251 | 16 |
| icosa-gothic | 13 | — | 37.312 | 39.096 | 39.096 (61) | 0/244 | 16 |
| woven-snub-gothic | 14 | — | 34.764 | 38.830 | 38.830 (1,725) | 0/251 | 16 |
| trunctet-roundover | 14 | — | 33.410 | 37.534 | 37.534 (438) | 0/251 | 16 |
| dodeca-baroque | 14 | — | 32.571 | 34.408 | 34.408 (1,312) | 0/251 | 16 |
| icosidodec-gothic | 14 | — | 28.779 | 32.649 | 32.649 (1,194) | 0/251 | 16 |
| truncoct-girih | 14 | — | 26.669 | 32.500 | 32.500 (768) | 0/251 | 16 |

### Authored departures

Knotwork holds each preset for 240 authored draws. Each departure is a 12-frame Collapse.

| Departure | Presets | Live frames | Peak ms (frame) | Spilled |
|---|---|---:|---:|---:|
| Collapse | icosa-gothic → trunctet-roundover | 240–251 | 38.220 (240) | 0/12 |
| Collapse | trunctet-roundover → dodeca-gothic | 491–502 | 43.120 (502) | 0/12 |
| Collapse | dodeca-gothic → truncoct-girih | 742–753 | 43.370 (742) | 0/12 |
| Collapse | truncoct-girih → icosidodec-gothic | 993–1,004 | 31.094 (1,004) | 0/12 |
| Collapse | icosidodec-gothic → dodeca-baroque | 1,244–1,255 | 34.202 (1,255) | 0/12 |
| Collapse | dodeca-baroque → woven-snub-gothic | 1,495–1,506 | 37.713 (1,506) | 0/12 |
| Collapse | woven-snub-gothic → woven-trunccubo-lobed | 1,746–1,757 | 49.842 (1,757) | 0/12 |
| Collapse | woven-trunccubo-lobed → woven-icosa-lobed | 1,997–2,008 | 47.696 (1,997) | 0/12 |
| Collapse | woven-icosa-lobed → woven-icosa-triskele | 2,248–2,259 | 44.398 (2,249) | 0/12 |
| Collapse | woven-icosa-triskele → woven-trunccubo-triskele | 2,499–2,510 | 46.334 (2,510) | 0/12 |
| Collapse | woven-trunccubo-triskele → icosa-gothic | 2,750–2,754 | 45.802 (2,750) | 0/5 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 171.003657 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.503 / 1.624 / 40.250 us   2.99%
  isr_pack            2304.0/s 4.535 / 6.472 / 19.508 us   1.49%
  isr_dma_submit      2304.0/s 0.581 / 0.956 / 12.110 us   0.22%
```

The inclusive wake share leaves about 60.63 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 36.044 ms per draw (94.86% of root cycles).
2. `fx_advance` averaged 1.501 ms per draw (3.95% of root cycles).
3. `palette_cycle_step` averaged 1.412 ms per draw (3.72% of root cycles).
4. `fx_prepare_column` averaged 1.130 ms per draw (2.97% of root cycles).
5. `pov_preserve_half` averaged 0.140 ms per draw (0.37% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/knotwork-collapse-5b38d6316/knotwork_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
