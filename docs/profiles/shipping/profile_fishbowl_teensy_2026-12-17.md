# Fishbowl on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Fishbowl profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/fishbowl_ship.log`. Raw log mtime 2026-12-17 19:38, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `2de5ad4b8eba53b7f9799ea39bba86d58a94da2ce855605463264c92d60e66ad` |
| Profile ELF | `74eccee07e78980991af6f70c21bc71361bf73f8d794040c8fb00cbbea3bd7a3` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:141416, data:148684, headers:8908   free for files:1732608 / RAM1: variables:314080, code:42392, padding:23144   free for local variables:144672 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 481–512, the root measured 443,358,901 cycles at 600 MHz against 738,930 µs of measured wall time. The difference was 2.03 ppm.

## Frame cadence

**Live peak 28.048 ms at frame 215**. Render averaged 21.915 ms with 0 spills over 942 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 1.568 ms to render and 1.569 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.395390 s and 60.395504 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–943. The full playlist handoff was outside the standalone measurement. Frames 944–960 sit inside the completion uncertainty. They peaked at 25.390 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 28.048, spilled 🟢 0/942 (0.00%).

README setup frame 1: 1.568 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 193–224)

```text
frame                             24.533 ms  14.7199 Mcyc 100.0% x1
  pov_preserve_half               140.70 us    84.42 kcyc   0.6% x1
  fish_multiline_draw             10.616 ms   6.3696 Mcyc  43.3% x1
  fish_build_vertices             12.815 ms   7.6891 Mcyc  52.2% x1
  fish_noise_prepare               10.04 us     6.02 kcyc   0.0% x1
  fish_timeline_step              194.04 us   116.43 kcyc   0.8% x1
    animation_noise_clock           0.19 us     0.11 kcyc   0.0% x1
  canvas_clear                     92.60 us    55.56 kcyc   0.4% x1
  canvas_buffer_wait                2.14 us     1.28 kcyc   0.0% x1
```

Wall min/mean/max was 22.054/24.533/28.049 ms.
Render peaked at 28.048 ms and averaged 24.532 ms.
The `fish_build_vertices` scope averaged 12.815 ms per draw.

### Mid-show readout (frames 481–512)

```text
frame                             23.092 ms  13.8550 Mcyc 100.0% x1
  pov_preserve_half               140.38 us    84.23 kcyc   0.6% x1
  fish_multiline_draw              9.146 ms   5.4878 Mcyc  39.6% x1
  fish_build_vertices             12.860 ms   7.7159 Mcyc  55.7% x1
  fish_noise_prepare               10.65 us     6.39 kcyc   0.0% x1
  fish_timeline_step              182.40 us   109.44 kcyc   0.8% x1
    animation_noise_clock           0.19 us     0.11 kcyc   0.0% x1
  canvas_clear                     92.34 us    55.40 kcyc   0.4% x1
  canvas_buffer_wait                2.29 us     1.37 kcyc   0.0% x1
```

Wall min/mean/max was 21.722/23.091/24.122 ms.
Render peaked at 24.121 ms and averaged 23.090 ms.
The `fish_build_vertices` scope averaged 12.860 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.013829 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.470 / 1.471 / 26.455 us   2.71%
  isr_pack            2304.0/s 4.535 / 5.205 / 22.170 us   1.20%
  isr_dma_submit      2304.0/s 0.581 / 0.936 / 12.203 us   0.22%
```

The inclusive wake share leaves about 60.81 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fish_build_vertices` averaged 12.417 ms per draw (55.20% of root cycles).
2. `fish_multiline_draw` averaged 8.997 ms per draw (40.00% of root cycles).
3. `fish_timeline_step` averaged 0.190 ms per draw (0.85% of root cycles).
4. `pov_preserve_half` averaged 0.140 ms per draw (0.62% of root cycles).
5. `canvas_clear` averaged 0.092 ms per draw (0.41% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/fishbowl_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
