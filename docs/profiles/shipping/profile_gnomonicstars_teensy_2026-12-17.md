# GnomonicStars on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh GnomonicStars profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/gnomonicstars_ship.log`. Raw log mtime 2026-12-17 19:42, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `03c86576545a2fecebc35003c9cbba0e737613fd545057a4ff38e8b7679b1250` |
| Profile ELF | `49c8590e5e8de7e195fa3d9ba87a082568f4a6788c34b4487849895716da0b86` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:72824, data:149188, headers:8388   free for files:1801216 / RAM1: variables:314080, code:20920, padding:11848   free for local variables:177440 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 193–224, the root measured 357,158,430 cycles at 600 MHz against 595,264 µs of measured wall time. The difference was 0.08 ppm.

## Frame cadence

**Live peak 28.251 ms at frame 787**. Render averaged 12.214 ms with 0 spills over 929 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 15.410 ms to render and 15.411 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.390517 s and 60.388887 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–930. The full playlist handoff was outside the standalone measurement. Frames 931–960 sit inside the completion uncertainty. They peaked at 23.372 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 28.251, spilled 🟢 0/929 (0.00%).

README setup frame 1: 15.410 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 769–800)

```text
frame                             15.076 ms   9.0458 Mcyc 100.0% x1
  pov_preserve_half               139.86 us    83.91 kcyc   0.9% x1
  gn_draw_stars                   14.771 ms   8.8628 Mcyc  98.0% x1
    gn_star_scan                  13.136 ms   7.8816 Mcyc  87.1% x242
  gn_timeline_step                 69.51 us    41.71 kcyc   0.5% x1
    animation_mobius_step          23.06 us    13.84 kcyc   0.2% x1
  canvas_clear                     86.37 us    51.82 kcyc   0.6% x1
  canvas_buffer_wait                0.15 us     0.09 kcyc   0.0% x1
```

Wall min/mean/max was 5.739/15.076/28.251 ms.
Render peaked at 28.251 ms and averaged 15.076 ms.
The `gn_draw_stars` scope averaged 14.771 ms per draw.

### Mid-show readout (frames 449–480)

```text
frame                              9.598 ms   5.7590 Mcyc 100.0% x1
  pov_preserve_half               142.52 us    85.51 kcyc   1.5% x1
  gn_draw_stars                    9.293 ms   5.5755 Mcyc  96.8% x1
    gn_star_scan                   7.615 ms   4.5690 Mcyc  79.3% x244
  gn_timeline_step                 68.58 us    41.15 kcyc   0.7% x1
    animation_mobius_step          26.19 us    15.71 kcyc   0.3% x1
  canvas_clear                     86.31 us    51.79 kcyc   0.9% x1
  canvas_buffer_wait                0.15 us     0.09 kcyc   0.0% x1
```

Wall min/mean/max was 5.447/9.598/13.940 ms.
Render peaked at 13.940 ms and averaged 9.598 ms.
The `gn_draw_stars` scope averaged 9.293 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.005140 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.565 / 1.485 / 25.003 us   2.74%
  isr_pack            2304.0/s 4.535 / 5.562 / 9.658 us   1.28%
  isr_dma_submit      2304.0/s 0.586 / 0.930 / 6.820 us   0.21%
```

The inclusive wake share leaves about 60.79 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `gn_draw_stars` averaged 11.963 ms per draw (97.52% of root cycles).
2. `gn_star_scan` averaged 10.260 ms per draw (83.64% of root cycles).
3. `pov_preserve_half` averaged 0.142 ms per draw (1.16% of root cycles).
4. `canvas_clear` averaged 0.086 ms per draw (0.70% of root cycles).
5. `gn_timeline_step` averaged 0.067 ms per draw (0.54% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/gnomonicstars_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
