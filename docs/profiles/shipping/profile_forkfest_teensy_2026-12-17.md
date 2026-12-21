# ForkFest on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 63 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh ForkFest profile 63 16` |

Raw capture `build/prof/sweep-f0b565473/forkfest_ship.log`. Raw log mtime 2026-12-17 19:47, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `27d17d1269e60a24b4e7cc4f03435899f14c8b157fe99c0fcb43f60aa7b00143` |
| Profile ELF | `7e7cbe7a2a13eeafed1a7381cc887051ed8864bc11dc7edc68595774934d4f61` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:233032, data:158184, headers:9168   free for files:1631232 / RAM1: variables:313952, code:42600, padding:22936   free for local variables:144800 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 609–624, the root measured 348,039,122 cycles at 600 MHz against 580,066 µs of measured wall time. The difference was 1.37 ppm.

## Frame cadence

**Live peak 47.059 ms at frame 871**. Render averaged 27.384 ms with 0 spills over 946 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 1.339 ms to render and 1.339 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 59.404716 s and 60.399662 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–947. The full playlist handoff was outside the standalone measurement. Frames 948–960 sit inside the completion uncertainty. They peaked at 44.375 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 47.059, spilled 🟢 0/946 (0.00%).

README setup frame 1: 1.339 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 865–880)

```text
frame                             36.627 ms  21.9760 Mcyc 100.0% x1
  pov_preserve_half               136.82 us    82.09 kcyc   0.4% x1
  ff_render                       16.461 ms   9.8766 Mcyc  44.9% x1
  ff_advance                      19.858 ms  11.9146 Mcyc  54.2% x1
  canvas_clear                     92.01 us    55.21 kcyc   0.3% x1
  canvas_buffer_wait                0.97 us     0.58 kcyc   0.0% x1
```

Wall min/mean/max was 28.800/36.626/47.060 ms.
Render peaked at 47.059 ms and averaged 36.626 ms.
The `ff_render` scope averaged 16.461 ms per draw.

### Mid-show readout (frames 465–480)

```text
frame                             31.606 ms  18.9639 Mcyc 100.0% x1
  pov_preserve_half               136.33 us    81.80 kcyc   0.4% x1
  ff_render                       15.047 ms   9.0284 Mcyc  47.6% x1
  ff_advance                      16.253 ms   9.7519 Mcyc  51.4% x1
  canvas_clear                     91.40 us    54.84 kcyc   0.3% x1
  canvas_buffer_wait                0.89 us     0.53 kcyc   0.0% x1
```

Wall min/mean/max was 24.085/31.606/38.036 ms.
Render peaked at 38.036 ms and averaged 31.606 ms.
The `ff_render` scope averaged 15.047 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 58.024916 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.515 / 1.513 / 26.965 us   2.79%
  isr_pack            2304.0/s 4.535 / 5.455 / 9.058 us   1.26%
  isr_dma_submit      2304.0/s 0.605 / 0.949 / 15.146 us   0.22%
```

The inclusive wake share leaves about 60.76 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `ff_advance` averaged 14.588 ms per draw (52.61% of root cycles).
2. `ff_render` averaged 12.832 ms per draw (46.27% of root cycles).
3. `pov_preserve_half` averaged 0.137 ms per draw (0.50% of root cycles).
4. `canvas_clear` averaged 0.092 ms per draw (0.33% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/forkfest_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
