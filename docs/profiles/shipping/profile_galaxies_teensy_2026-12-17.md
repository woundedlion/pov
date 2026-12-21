# Galaxies on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 63 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh Galaxies profile 63 16` |

Raw capture `build/prof/sweep-f0b565473/galaxies_ship.log`. Raw log mtime 2026-12-17 19:49, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `25cccc5127bbc7b51f3893f87fbeb9173eb6f10dfc6b8268d48774abaebe18d5` |
| Profile ELF | `8650dcc539f9553570c718e3b5d2b35e33d90aef22c8f073258e2eb246830fc4` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:86296, data:149620, headers:8820   free for files:1786880 / RAM1: variables:313984, code:24760, padding:8008   free for local variables:177536 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 865–880, the root measured 411,741,880 cycles at 600 MHz against 686,234 µs of measured wall time. The difference was 3.59 ppm.

## Frame cadence

**Live peak 43.548 ms at frame 881**. Render averaged 24.686 ms with 0 spills over 949 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 1.433 ms to render and 1.436 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 59.415338 s and 60.415528 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–950. The full playlist handoff was outside the standalone measurement. Frames 951–957 sit inside the completion uncertainty. They peaked at 43.162 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 43.548, spilled 🟢 0/949 (0.00%).

README setup frame 1: 1.433 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 881–896)

```text
frame                             42.375 ms  25.4249 Mcyc 100.0% x1
  pov_preserve_half               145.61 us    87.37 kcyc   0.3% x1
  gx_draw_particles               15.043 ms   9.0255 Mcyc  35.5% x1
  gx_particle_step                26.992 ms  16.1950 Mcyc  63.7% x1
  gx_timeline_step                 59.44 us    35.66 kcyc   0.1% x1
  canvas_clear                     89.60 us    53.76 kcyc   0.2% x1
  canvas_buffer_wait                1.34 us     0.81 kcyc   0.0% x1
```

Wall min/mean/max was 41.329/42.374/43.549 ms.
Render peaked at 43.548 ms and averaged 42.374 ms.
The `gx_particle_step` scope averaged 26.992 ms per draw.

### Mid-show readout (frames 465–480)

```text
frame                             25.469 ms  15.2812 Mcyc 100.0% x1
  pov_preserve_half               146.61 us    87.97 kcyc   0.6% x1
  gx_draw_particles                9.085 ms   5.4512 Mcyc  35.7% x1
  gx_particle_step                16.043 ms   9.6261 Mcyc  63.0% x1
  gx_timeline_step                 59.80 us    35.88 kcyc   0.2% x1
  canvas_clear                     89.70 us    53.82 kcyc   0.4% x1
  canvas_buffer_wait                1.41 us     0.85 kcyc   0.0% x1
```

Wall min/mean/max was 25.056/25.468/26.093 ms.
Render peaked at 26.092 ms and averaged 25.468 ms.
The `gx_particle_step` scope averaged 16.043 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 58.039698 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.481 / 1.519 / 26.990 us   2.80%
  isr_pack            2304.0/s 4.535 / 5.815 / 9.505 us   1.34%
  isr_dma_submit      2304.0/s 0.578 / 0.938 / 8.516 us   0.22%
```

The inclusive wake share leaves about 60.75 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `gx_particle_step` averaged 15.905 ms per draw (63.75% of root cycles).
2. `gx_draw_particles` averaged 8.714 ms per draw (34.93% of root cycles).
3. `pov_preserve_half` averaged 0.145 ms per draw (0.58% of root cycles).
4. `canvas_clear` averaged 0.090 ms per draw (0.36% of root cycles).
5. `gx_timeline_step` averaged 0.056 ms per draw (0.22% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/galaxies_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
