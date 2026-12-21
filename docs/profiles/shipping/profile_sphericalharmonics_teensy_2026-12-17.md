# SphericalHarmonics on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It replaces the previous canonical capture in `profile_sphericalharmonics_teensy_2026-12-13.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 105 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh SphericalHarmonics profile 105 16` |

Raw capture `build/prof/sweep-f0b565473/sphericalharmonics_com3_retry2_ship.log`. Raw log mtime 2026-12-17 20:29, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `9d99520db4445a8ff2fcd5276b7aa3104d9a8cab6f82026d04080fdc8e27dbe3` |
| Profile ELF | `aadfa77f25811bfc391011a761501d6053be188a90d1b94a7f71915254d04196` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:45168, data:145412, headers:9100   free for files:1831936 / RAM1: variables:312928, code:13160, padding:19608   free for local variables:178592 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 673–688, the root measured 114,252,360 cycles at 600 MHz against 190,421 µs of measured wall time. The difference was 2.10 ppm.

## Frame cadence

**Live peak 11.989 ms at frame 1,116** during sh-l4-m4. Render averaged 11.235 ms with 0 spills over 1,519 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 19.907 ms to render and 19.909 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 96 s slot (768 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 95.384747 s and 96.384801 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–1,520. The full playlist handoff was outside the standalone measurement. Frames 1,521–1,536 sit inside the completion uncertainty. They peaked at 10.888 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 11.989 (24), spilled 🟢 0/1519 (0.00%).

README setup frame 1: 19.907 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 1,105–1,120)

```text
frame                             11.934 ms   7.1602 Mcyc 100.0% x1
  pov_preserve_half               142.95 us    85.77 kcyc   1.2% x1
  sh_rasterize                    11.663 ms   6.9980 Mcyc  97.7% x1
  sh_timeline_step                 31.00 us    18.60 kcyc   0.3% x1
  canvas_clear                     85.88 us    51.53 kcyc   0.7% x1
  canvas_buffer_wait                0.14 us     0.09 kcyc   0.0% x1
```

Wall min/mean/max was 11.899/11.933/11.989 ms.
Render peaked at 11.989 ms and averaged 11.934 ms.
The `sh_rasterize` scope averaged 11.663 ms per draw.

### Readout crossing a preset change (frames 1,137–1,152)

```text
frame                             11.862 ms   7.1174 Mcyc 100.0% x1
  pov_preserve_half               147.37 us    88.42 kcyc   1.2% x1
  sh_rasterize                    11.584 ms   6.9504 Mcyc  97.7% x1
  sh_timeline_step                 34.28 us    20.57 kcyc   0.3% x1
  canvas_clear                     86.20 us    51.72 kcyc   0.7% x1
  canvas_buffer_wait                0.14 us     0.09 kcyc   0.0% x1
```

Wall min/mean/max was 11.805/11.862/11.951 ms.
Render peaked at 11.951 ms and averaged 11.862 ms.
The `sh_rasterize` scope averaged 11.584 ms per draw.

### Per-preset table

The effect morphs between harmonic anchors continuously. Each row describes the observed morph toward the named mode and includes the full live cost for that anchor.

| Preset or mode | Windows | V/E/F/I | `sh_rasterize` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| sh-l4-m4 | 1 | — | 11.663 | — | 11.989 (1,116) | 0/64 | 16 |
| sh-l4-m-3 | 1 | — | 11.623 | — | 11.942 (675) | 0/64 | 16 |
| sh-l4-m-4 | 1 | — | 11.491 | — | 11.845 (601) | 0/64 | 16 |
| sh-l4-m-2 | 1 | — | 11.491 | — | 11.859 (704) | 0/64 | 16 |
| sh-l4-m3 | 1 | — | 11.464 | — | 11.788 (1,051) | 0/64 | 16 |
| sh-l4-m2 | 1 | — | 11.348 | — | 11.708 (987) | 0/64 | 16 |
| sh-l4-m-1 | 1 | — | 11.302 | — | 11.673 (768) | 0/64 | 16 |
| sh-l3-m3 | 1 | — | 11.203 | — | 11.522 (545) | 0/64 | 16 |
| sh-l3-m-2 | 1 | — | 11.179 | — | 11.497 (225) | 0/64 | 16 |
| sh-l3-m-3 | 1 | — | 11.062 | — | 11.424 (166) | 0/64 | 16 |
| sh-l3-m2 | 1 | — | 11.050 | — | 11.399 (479) | 0/64 | 16 |
| sh-l2-m0 | 1 | — | 11.043 | — | 11.861 (1,152) | 0/64 | 16 |
| sh-l3-m-1 | 1 | — | 11.028 | — | 11.406 (283) | 0/64 | 16 |
| sh-l4-m0 | 1 | — | 10.995 | — | 11.647 (832) | 0/64 | 16 |
| sh-l4-m1 | 1 | — | 10.990 | — | 11.337 (914) | 0/64 | 16 |
| sh-l3-m0 | 1 | — | 10.791 | — | 11.315 (320) | 0/64 | 16 |
| sh-l2-m2 | 1 | — | 10.788 | — | 11.131 (91) | 0/64 | 16 |
| sh-l3-m1 | 1 | — | 10.760 | — | 11.155 (412) | 0/64 | 16 |
| sh-l2-m-2 | 1 | — | 10.744 | — | 11.071 (1,455) | 0/64 | 16 |
| sh-l1-m1 | 1 | — | 10.662 | — | 11.001 (1,356) | 0/64 | 16 |
| sh-l2-m-1 | 1 | — | 10.458 | — | 10.854 (1,501) | 0/49 | 16 |
| sh-l2-m1 | 2 | — | 10.446 | — | 10.842 (20) | 0/62 | 16 |
| sh-l1-m-1 | 1 | — | 10.201 | — | 11.205 (1,216) | 0/64 | 16 |
| sh-l1-m0 | 1 | — | 10.171 | — | 10.592 (1,308) | 0/64 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 94.000022 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.495 / 1.704 / 20.156 us   3.14%
  isr_pack            2304.0/s 6.683 / 7.447 / 10.405 us   1.72%
  isr_dma_submit      2304.0/s 0.580 / 0.930 / 1.216 us   0.21%
```

The inclusive wake share leaves about 60.54 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `sh_rasterize` averaged 10.962 ms per draw (97.52% of root cycles).
2. `pov_preserve_half` averaged 0.148 ms per draw (1.32% of root cycles).
3. `canvas_clear` averaged 0.086 ms per draw (0.77% of root cycles).
4. `sh_timeline_step` averaged 0.034 ms per draw (0.30% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/sphericalharmonics_com3_retry2_ship.log validate --scope sh_timeline_step` for raw-window diagnostics, then apply the slot cutoff above.
