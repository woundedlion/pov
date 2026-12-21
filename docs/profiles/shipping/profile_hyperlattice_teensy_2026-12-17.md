# HyperLattice on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 303 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh HyperLattice profile 303 16` |

Raw capture `build/prof/sweep-f0b565473/hyperlattice_ship.log`. Raw log mtime 2026-12-17 19:57, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `be270b4423e77edb42996eeba80f9603063c71655910efa0a35d8b9b20df1ca5` |
| Profile ELF | `ce23d175ea24f856a42e8342caeb72e249ad7d9ddbab69a67fe0b588fe12aba6` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:133240, data:149236, headers:8340   free for files:1740800 / RAM1: variables:313024, code:14376, padding:18392   free for local variables:178496 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 3,089–3,104, the root measured 458,994,930 cycles at 600 MHz against 764,991 µs of measured wall time. The difference was 0.72 ppm.

## Frame cadence

**Live peak 56.408 ms at frame 3,209** during Fade (octet-4d-flight → shell-flight). Render averaged 30.131 ms with 0 spills over 4,786 confirmed live draws. Held-preset render peaked at 49.425 ms with 0 spills over 2,866 draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 45.922 ms to render and 45.923 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 300 s slot (2,400 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 299.406330 s and 300.406916 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–4,787. The full playlist handoff was outside the standalone measurement. Frames 4,788–4,800 sit inside the completion uncertainty. They peaked at 33.486 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 56.408 (9), spilled 🟢 0/4786 (0.00%).

README setup frame 1: 45.922 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 3,201–3,216)

```text
frame                             47.117 ms  28.2701 Mcyc 100.0% x1
  pov_preserve_half               137.93 us    82.76 kcyc   0.3% x1
  hl_shader_draw                  45.054 ms  27.0325 Mcyc  95.6% x1
  palette_cycle_step               1.434 ms   860.26 kcyc   3.0% x1
  hl_timeline_step                 38.69 us    23.21 kcyc   0.1% x1
  canvas_clear                     94.78 us    56.87 kcyc   0.2% x1
  canvas_buffer_wait                2.27 us     1.36 kcyc   0.0% x1
```

Wall min/mean/max was 40.787/47.116/56.410 ms.
Render peaked at 56.408 ms and averaged 47.115 ms.
The `hl_shader_draw` scope averaged 45.054 ms per draw.

### Morph transition (frames 2,097–2,112)

```text
frame                             30.659 ms  18.3951 Mcyc 100.0% x1
  pov_preserve_half               143.73 us    86.24 kcyc   0.5% x1
  hl_shader_draw                  28.612 ms  17.1672 Mcyc  93.3% x1
  palette_cycle_step               1.385 ms   831.12 kcyc   4.5% x1
  hl_timeline_step                 74.42 us    44.65 kcyc   0.2% x1
  canvas_clear                     94.27 us    56.56 kcyc   0.3% x1
  canvas_buffer_wait                2.06 us     1.24 kcyc   0.0% x1
```

Wall min/mean/max was 29.623/30.658/31.849 ms.
Render peaked at 31.847 ms and averaged 30.657 ms.
The `hl_shader_draw` scope averaged 28.612 ms per draw.

### Fade transition (frames 3,201–3,216)

```text
frame                             47.117 ms  28.2701 Mcyc 100.0% x1
  pov_preserve_half               137.93 us    82.76 kcyc   0.3% x1
  hl_shader_draw                  45.054 ms  27.0325 Mcyc  95.6% x1
  palette_cycle_step               1.434 ms   860.26 kcyc   3.0% x1
  hl_timeline_step                 38.69 us    23.21 kcyc   0.1% x1
  canvas_clear                     94.78 us    56.87 kcyc   0.2% x1
  canvas_buffer_wait                2.27 us     1.36 kcyc   0.0% x1
```

Wall min/mean/max was 40.787/47.116/56.410 ms.
Render peaked at 56.408 ms and averaged 47.115 ms.
The `hl_shader_draw` scope averaged 45.054 ms per draw.

### Per-preset table

Hold means exclude every authored departure in the slot. Peak and spill buckets retain all draws and assign each to the installed preset.

| Preset or mode | Windows | V/E/F/I | `hl_shader_draw` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| octet-4d-flight | 19 | — | 42.649 | 49.425 | 56.408 (3,209) | 0/559 | 16 |
| shell-4d-flight | 19 | — | 31.540 | 36.185 | 36.185 (4,603) | 0/435 | 16 |
| octet-wide-flight | 19 | — | 27.946 | 31.858 | 31.858 (2,284) | 0/679 | 16 |
| shell-close-flight | 19 | — | 27.031 | 34.278 | 34.278 (4,161) | 0/679 | 16 |
| octet-flight | 19 | — | 26.256 | 31.309 | 32.767 (1,649) | 0/439 | 16 |
| hypercube-flight | 19 | — | 25.712 | 38.397 | 38.397 (1,200) | 0/559 | 16 |
| cubic-wide-flight | 19 | — | 24.152 | 29.675 | 29.675 (579) | 0/679 | 16 |
| cubic-flight | 18 | — | 23.785 | 27.568 | 27.568 (105) | 0/318 | 16 |
| shell-flight | 19 | — | 23.154 | 30.141 | 30.141 (3,567) | 0/439 | 16 |

### Authored departures

HyperLattice holds presets for 320 authored draws. Each departure takes 240 draws. Cubic, octet and shell morph into their paired flight, and the other departures fade.

| Departure | Presets | Live frames | Peak ms (frame) | Spilled |
|---|---|---:|---:|---:|
| Morph | cubic-flight → cubic-wide-flight | 320–559 | 28.059 (460) | 0/240 |
| Fade | cubic-wide-flight → hypercube-flight | 879–1,118 | 29.578 (1,060) | 0/240 |
| Fade | hypercube-flight → octet-flight | 1,438–1,677 | 32.767 (1,649) | 0/240 |
| Morph | octet-flight → octet-wide-flight | 1,997–2,236 | 31.847 (2,111) | 0/240 |
| Fade | octet-wide-flight → octet-4d-flight | 2,556–2,795 | 48.196 (2,689) | 0/240 |
| Fade | octet-4d-flight → shell-flight | 3,115–3,354 | 56.408 (3,209) | 0/240 |
| Morph | shell-flight → shell-close-flight | 3,674–3,913 | 30.564 (3,840) | 0/240 |
| Fade | shell-close-flight → shell-4d-flight | 4,233–4,472 | 35.920 (4,397) | 0/240 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 298.006817 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.508 / 1.674 / 27.688 us   3.08%
  isr_pack            2304.0/s 4.535 / 6.831 / 10.731 us   1.57%
  isr_dma_submit      2304.0/s 0.578 / 0.938 / 10.756 us   0.22%
```

The inclusive wake share leaves about 60.57 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `hl_shader_draw` averaged 28.133 ms per draw (93.33% of root cycles).
2. `palette_cycle_step` averaged 1.403 ms per draw (4.65% of root cycles).
3. `pov_preserve_half` averaged 0.144 ms per draw (0.48% of root cycles).
4. `canvas_clear` averaged 0.095 ms per draw (0.32% of root cycles).
5. `hl_timeline_step` averaged 0.030 ms per draw (0.10% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/hyperlattice_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
