# HopfFibration on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh HopfFibration profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/hopffibration_ship.log`. Raw log mtime 2026-12-17 19:41, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `256eae5da21507558386e45bde84c0836e8dbbc50b7c085d429f49e042b770c8` |
| Profile ELF | `7a37a0dbd077c00c7d6ccd6c82c52940779c8383c00ad61ce25375b1bea83f05` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:131720, data:145976, headers:9024   free for files:1744896 / RAM1: variables:312992, code:35672, padding:29864   free for local variables:145760 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 193–224, the root measured 857,150,829 cycles at 600 MHz against 1,428,585 µs of measured wall time. The difference was 0.20 ppm.

## Frame cadence

**Live peak 52.800 ms at frame 822**. Render averaged 25.033 ms with 0 spills over 945 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 0.685 ms to render and 0.686 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.383754 s and 60.397625 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–946. The full playlist handoff was outside the standalone measurement. Frames 947–960 sit inside the completion uncertainty. They peaked at 39.251 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 52.800, spilled 🟢 0/945 (0.00%).

README setup frame 1: 0.685 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 801–832)

```text
frame                             38.159 ms  22.8957 Mcyc 100.0% x1
  pov_preserve_half               136.33 us    81.80 kcyc   0.4% x1
  hf_render_trails                37.628 ms  22.5768 Mcyc  98.6% x1
  hf_project_record               185.38 us   111.23 kcyc   0.5% x1
  hf_advance_tumble                 8.78 us     5.27 kcyc   0.0% x1
  hf_timeline_step                 80.78 us    48.47 kcyc   0.2% x1
  canvas_clear                     90.87 us    54.52 kcyc   0.2% x1
  canvas_buffer_wait                1.27 us     0.76 kcyc   0.0% x1
```

Wall min/mean/max was 11.958/38.159/52.802 ms.
Render peaked at 52.800 ms and averaged 38.158 ms.
The `hf_render_trails` scope averaged 37.628 ms per draw.

### Mid-show readout (frames 449–480)

```text
frame                             33.982 ms  20.3891 Mcyc 100.0% x1
  pov_preserve_half               143.77 us    86.26 kcyc   0.4% x1
  hf_render_trails                33.453 ms  20.0719 Mcyc  98.4% x1
  hf_project_record               180.09 us   108.06 kcyc   0.5% x1
  hf_advance_tumble                 8.38 us     5.03 kcyc   0.0% x1
  hf_timeline_step                 78.59 us    47.16 kcyc   0.2% x1
  canvas_clear                     90.73 us    54.44 kcyc   0.3% x1
  canvas_buffer_wait                1.24 us     0.74 kcyc   0.0% x1
```

Wall min/mean/max was 26.995/33.981/46.014 ms.
Render peaked at 46.013 ms and averaged 33.981 ms.
The `hf_render_trails` scope averaged 33.453 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 55.987086 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.565 / 1.577 / 27.818 us   2.91%
  isr_pack            2304.0/s 4.535 / 6.158 / 9.895 us   1.42%
  isr_dma_submit      2304.0/s 0.585 / 0.940 / 11.971 us   0.22%
```

The inclusive wake share leaves about 60.68 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `hf_render_trails` averaged 25.007 ms per draw (97.99% of root cycles).
2. `hf_project_record` averaged 0.176 ms per draw (0.69% of root cycles).
3. `pov_preserve_half` averaged 0.141 ms per draw (0.55% of root cycles).
4. `canvas_clear` averaged 0.095 ms per draw (0.37% of root cycles).
5. `hf_timeline_step` averaged 0.074 ms per draw (0.29% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/hopffibration_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
