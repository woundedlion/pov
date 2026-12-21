# DreamBalls on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 203 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh DreamBalls profile 203 16` |

Raw capture `build/prof/sweep-f0b565473/dreamballs_ship.log`. Raw log mtime 2026-12-17 20:07, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `53332af7ae40c0c91b87b119169694546161ba90bff1615f0bec77d70985d76e` |
| Profile ELF | `b56ab2503ec9d1be2765bdd09a0507f9962e7f635d4c5a19a300c7362d0ca67d` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:156256, data:189992, headers:9080   free for files:1676288 / RAM1: variables:314176, code:37208, padding:28328   free for local variables:144576 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 2,769–2,784, the root measured 458,653,077 cycles at 600 MHz against 764,423 µs of measured wall time. The difference was 1.58 ppm.

## Frame cadence

**Live peak 50.071 ms at frame 2,752** during preset 9. Render averaged 28.060 ms with 0 spills over 3,186 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 48.206 ms to render and 48.206 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 200 s slot (1,600 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 199.406176 s and 200.374601 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–3,187. The full playlist handoff was outside the standalone measurement. Frames 3,188–3,200 sit inside the completion uncertainty. They peaked at 34.097 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 50.071 (10), spilled 🟢 0/3186 (0.00%).

README setup frame 1: 48.206 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 2,737–2,752)

```text
frame                             47.429 ms  28.4575 Mcyc 100.0% x1
  pov_preserve_half               144.69 us    86.81 kcyc   0.3% x1
  db_timeline_step                47.158 ms  28.2945 Mcyc  99.4% x1
    db_draw                       47.033 ms  28.2200 Mcyc  99.2% x1
      db_draw_scene               47.032 ms  28.2190 Mcyc  99.2% x1
        db_mesh_plot              45.616 ms  27.3699 Mcyc  96.2% x6
        db_displace                1.152 ms   691.20 kcyc   2.4% x6
  canvas_clear                     86.07 us    51.64 kcyc   0.2% x1
  canvas_buffer_wait                1.72 us     1.03 kcyc   0.0% x1
```

Wall min/mean/max was 44.970/47.429/50.072 ms.
Render peaked at 50.071 ms and averaged 47.428 ms.
The `db_timeline_step` scope averaged 47.158 ms per draw.

### Readout crossing a preset change (frames 2,865–2,880)

```text
frame                             42.984 ms  25.7905 Mcyc 100.0% x1
  pov_preserve_half               145.24 us    87.15 kcyc   0.3% x1
  db_timeline_step                42.716 ms  25.6293 Mcyc  99.4% x1
    db_draw                       42.595 ms  25.5572 Mcyc  99.1% x1
      db_draw_scene               42.594 ms  25.5563 Mcyc  99.1% x0.938
        db_mesh_plot              41.278 ms  24.7667 Mcyc  96.0% x5.62
        db_displace                1.074 ms   644.44 kcyc   2.5% x5.62
  canvas_clear                     85.48 us    51.29 kcyc   0.2% x1
  canvas_buffer_wait                1.98 us     1.19 kcyc   0.0% x1
```

Wall min/mean/max was 0.739/42.983/48.406 ms.
Render peaked at 48.405 ms and averaged 42.982 ms.
The `db_timeline_step` scope averaged 42.716 ms per draw.

### Per-preset table

Means use complete single-owner readouts away from the first and last readout of longer ownership intervals. The stream records ownership changes. When it lacks separate transition or construction markers, interior means describe the observed preset or morph and can include residual transition work. Peaks and spills retain every live draw.

| Preset or mode | Windows | V/E/F/I | `db_timeline_step` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| preset 9 | 17 | — | 45.366 | — | 50.071 (2,752) | 0/320 | 16 |
| preset 1 | 16 | — | 42.241 | — | 46.795 (212) | 0/318 | 16 |
| preset 8 | 17 | — | 32.974 | — | 37.709 (2,447) | 0/320 | 16 |
| preset 10 | 17 | — | 32.577 | — | 38.998 (3,090) | 0/308 | 16 |
| preset 4 | 17 | — | 26.158 | — | 31.325 (1,157) | 0/320 | 16 |
| preset 3 | 17 | — | 23.784 | — | 28.459 (840) | 0/320 | 16 |
| preset 2 | 17 | — | 23.292 | — | 28.009 (539) | 0/320 | 16 |
| preset 7 | 17 | — | 22.069 | — | 25.090 (1,973) | 0/320 | 16 |
| preset 6 | 17 | — | 16.379 | — | 19.791 (1,791) | 0/320 | 16 |
| preset 5 | 17 | — | 15.707 | — | 18.103 (1,477) | 0/320 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 197.992050 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.476 / 1.599 / 29.703 us   2.95%
  isr_pack            2304.0/s 4.535 / 6.401 / 17.138 us   1.47%
  isr_dma_submit      2304.0/s 0.580 / 0.941 / 13.106 us   0.22%
```

The inclusive wake share leaves about 60.66 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `db_timeline_step` averaged 27.743 ms per draw (99.05% of root cycles).
2. `db_draw` averaged 27.638 ms per draw (98.67% of root cycles).
3. `db_draw_scene` averaged 27.637 ms per draw (98.67% of root cycles).
4. `db_mesh_plot` averaged 26.988 ms per draw (96.35% of root cycles).
5. `db_displace` averaged 0.507 ms per draw (1.81% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/dreamballs_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
