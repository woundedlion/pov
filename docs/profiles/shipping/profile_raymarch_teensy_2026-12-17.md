# Raymarch on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 34 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Raymarch profile 34 32` |

Raw capture `build/prof/sweep-f0b565473/raymarch_ship.log`. Raw log mtime 2026-12-17 19:49, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `daba680b47b9cded23900a26e3d719f8632586ec1592053bde5a301a0e532c0a` |
| Profile ELF | `7c49a5de3b1e5c9263b0e84bc96ea8fa9f37fffa57310748ff2e85745ef35245` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:108728, data:186956, headers:8444   free for files:1727488 / RAM1: variables:313952, code:27480, padding:5288   free for local variables:177568 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 321–352, the root measured 956,560,051 cycles at 600 MHz against 1,594,267 µs of measured wall time. The difference was 0.16 ppm.

## Frame cadence

**Live peak 54.006 ms at frame 10**. Render averaged 48.782 ms with 0 spills over 470 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 97.203 ms to render and 97.203 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 30 s slot (240 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 28.423893 s and 30.418624 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–471. The full playlist handoff was outside the standalone measurement. Frames 472–480 sit inside the completion uncertainty. They peaked at 51.544 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 54.006, spilled 🟢 0/470 (0.00%).

README setup frame 1: 97.203 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 353–384)

```text
frame                             48.959 ms  29.3755 Mcyc 100.0% x1
  pov_preserve_half               132.95 us    79.77 kcyc   0.3% x1
  rm_shader_draw                  45.997 ms  27.5979 Mcyc  93.9% x1
  rm_timeline_step                347.67 us   208.60 kcyc   0.7% x1
  canvas_clear                     87.97 us    52.78 kcyc   0.2% x1
  canvas_buffer_wait                1.27 us     0.76 kcyc   0.0% x1
```

Wall min/mean/max was 43.906/48.959/53.395 ms.
Render peaked at 53.393 ms and averaged 48.958 ms.
The `rm_shader_draw` scope averaged 45.997 ms per draw.

### Mid-show readout (frames 225–256)

```text
frame                             47.230 ms  28.3382 Mcyc 100.0% x1
  pov_preserve_half               132.16 us    79.30 kcyc   0.3% x1
  rm_shader_draw                  44.265 ms  26.5592 Mcyc  93.7% x1
  rm_timeline_step                348.82 us   209.29 kcyc   0.7% x1
  canvas_clear                     87.74 us    52.64 kcyc   0.2% x1
  canvas_buffer_wait                1.48 us     0.89 kcyc   0.0% x1
```

Wall min/mean/max was 45.917/47.230/47.910 ms.
Render peaked at 47.909 ms and averaged 47.229 ms.
The `rm_shader_draw` scope averaged 44.265 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 26.005051 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.520 / 1.615 / 20.190 us   2.98%
  isr_pack            2304.0/s 4.535 / 6.230 / 9.840 us   1.44%
  isr_dma_submit      2304.0/s 0.581 / 0.937 / 5.078 us   0.22%
```

The inclusive wake share leaves about 60.64 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `rm_shader_draw` averaged 45.821 ms per draw (93.90% of root cycles).
2. `rm_timeline_step` averaged 0.348 ms per draw (0.71% of root cycles).
3. `pov_preserve_half` averaged 0.132 ms per draw (0.27% of root cycles).
4. `canvas_clear` averaged 0.088 ms per draw (0.18% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/raymarch_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
