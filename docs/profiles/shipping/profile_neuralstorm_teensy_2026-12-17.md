# NeuralStorm on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 75 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh NeuralStorm profile 75 16` |

Raw capture `build/prof/sweep-f0b565473/neuralstorm_ship.log`. Raw log mtime 2026-12-17 19:30, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `cf55c50989534121bbad0be969c0810ba4cacd84c6da3e5326f5ad660df21b2c` |
| Profile ELF | `116f01d63ab6d967db550c19aefd3af6fbee15400800387e3eaee0830e6bfcf3` |
| Phantasm ELF | `f9e5d3ee19834fc4fa875fec685fce36c6ccf7d65030c6e82b47927b573330c5` |

Profile image memory in bytes is `FLASH: code:72592, data:251992, headers:8216   free for files:1698816 / RAM1: variables:314208, code:21016, padding:11752   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 417–432, the root measured 311,613,332 cycles at 600 MHz against 519,357 µs of measured wall time. The difference was 2.79 ppm.

## Frame cadence

**Live peak 35.923 ms at frame 435** during Synapse. Render averaged 29.026 ms with 0 spills over 1,136 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 23.114 ms to render and 23.118 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 72 s slot (576 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 71.405176 s and 72.402301 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–1,137. The full playlist handoff was outside the standalone measurement. Frames 1,138–1,152 sit inside the completion uncertainty. They peaked at 30.623 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 35.923 (4), spilled 🟢 0/1136 (0.00%).

README setup frame 1: 23.114 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 433–448)

```text
frame                             31.288 ms  18.7728 Mcyc 100.0% x1
  pov_preserve_half               146.48 us    87.89 kcyc   0.5% x1
  ns_render                       20.357 ms  12.2141 Mcyc  65.1% x1
    ns_trails                     19.735 ms  11.8411 Mcyc  63.1% x1
  ns_advance                      10.580 ms   6.3480 Mcyc  33.8% x1
    ns_deposit                    735.61 us   441.37 kcyc   2.4% x1
    ns_integrate                   3.130 ms   1.8779 Mcyc  10.0% x1
    ns_steer                       5.864 ms   3.5185 Mcyc  18.7% x1
    ns_population                   7.26 us     4.35 kcyc   0.0% x1
    ns_field                      815.13 us   489.08 kcyc   2.6% x1
  ns_timeline_step                 65.30 us    39.18 kcyc   0.2% x1
  canvas_clear                     88.52 us    53.11 kcyc   0.3% x1
  canvas_buffer_wait                2.04 us     1.22 kcyc   0.0% x1
```

Wall min/mean/max was 26.207/31.288/35.925 ms.
Render peaked at 35.923 ms and averaged 31.286 ms.
The `ns_trails` scope averaged 19.735 ms per draw.

### Readout crossing a preset change (frames 225–240)

```text
frame                             30.354 ms  18.2127 Mcyc 100.0% x1
  pov_preserve_half               144.27 us    86.56 kcyc   0.5% x1
  ns_render                       18.732 ms  11.2392 Mcyc  61.7% x1
    ns_trails                     18.121 ms  10.8728 Mcyc  59.7% x1
  ns_advance                      11.268 ms   6.7611 Mcyc  37.1% x1
    ns_deposit                    741.76 us   445.06 kcyc   2.4% x1
    ns_integrate                   3.125 ms   1.8747 Mcyc  10.3% x1
    ns_steer                       5.850 ms   3.5103 Mcyc  19.3% x1
    ns_population                   8.18 us     4.91 kcyc   0.0% x1
    ns_field                       1.519 ms   911.18 kcyc   5.0% x1
  ns_timeline_step                 70.32 us    42.19 kcyc   0.2% x1
  canvas_clear                     91.73 us    55.04 kcyc   0.3% x1
  canvas_buffer_wait                1.87 us     1.12 kcyc   0.0% x1
```

Wall min/mean/max was 28.348/30.354/32.439 ms.
Render peaked at 32.437 ms and averaged 30.353 ms.
The `ns_trails` scope averaged 18.121 ms per draw.

### Per-preset table

Means use complete single-owner readouts away from the first and last readout of longer ownership intervals. The stream records ownership changes. When it lacks separate transition or construction markers, interior means describe the observed preset or morph and can include residual transition work. Peaks and spills retain every live draw.

| Preset or mode | Windows | V/E/F/I | `ns_trails` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| Synapse | 14 | — | 18.193 | — | 35.923 (435) | 0/303 | 16 |
| Neural Storm | 13 | — | 17.900 | — | 32.788 (105) | 0/238 | 16 |
| Bioluminescence | 14 | — | 17.135 | — | 32.117 (917) | 0/292 | 16 |
| Mycelium | 14 | — | 15.863 | — | 33.954 (550) | 0/303 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 69.999507 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.476 / 1.539 / 26.710 us   2.84%
  isr_pack            2304.0/s 4.535 / 5.862 / 9.776 us   1.35%
  isr_dma_submit      2304.0/s 0.576 / 0.933 / 11.530 us   0.21%
```

The inclusive wake share leaves about 60.73 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `ns_render` averaged 17.911 ms per draw (61.71% of root cycles).
2. `ns_trails` averaged 17.296 ms per draw (59.59% of root cycles).
3. `ns_advance` averaged 10.761 ms per draw (37.07% of root cycles).
4. `ns_steer` averaged 5.843 ms per draw (20.13% of root cycles).
5. `ns_integrate` averaged 3.121 ms per draw (10.75% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/neuralstorm_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
