# RingSpin on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh RingSpin profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/ringspin_ship.log`. Raw log mtime 2026-12-17 19:45, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `1fdff69e24267d1c5f0dd65d9b5ece14064a83f6ba46e919ca7b199a84604f36` |
| Profile ELF | `62a8b992eb99d09a583bd05421ba47c7ccb295ef2e6a85618988485cea9179f7` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:76016, data:148208, headers:8224   free for files:1799168 / RAM1: variables:313984, code:27240, padding:5528   free for local variables:177536 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 737–768, the root measured 774,353,780 cycles at 600 MHz against 1,290,585 µs of measured wall time. The difference was 3.59 ppm.

## Frame cadence

**Live peak 52.035 ms at frame 761**. Render averaged 37.484 ms with 0 spills over 948 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 3.351 ms to render and 3.351 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.406004 s and 60.414257 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–949. The full playlist handoff was outside the standalone measurement. Frames 950–960 sit inside the completion uncertainty. They peaked at 42.264 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 52.035, spilled 🟢 0/948 (0.00%).

README setup frame 1: 3.351 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 737–768)

```text
frame                             40.331 ms  24.1986 Mcyc 100.0% x1
  pov_preserve_half               140.98 us    84.59 kcyc   0.3% x1
  rs_draw_rings                   40.021 ms  24.0127 Mcyc  99.2% x1
    rs_ring_scan                  38.971 ms  23.3827 Mcyc  96.6% x76
  rs_timeline_step                 70.74 us    42.45 kcyc   0.2% x1
  canvas_clear                     86.53 us    51.92 kcyc   0.2% x1
  canvas_buffer_wait                1.23 us     0.74 kcyc   0.0% x1
```

Wall min/mean/max was 29.776/40.330/52.036 ms.
Render peaked at 52.035 ms and averaged 40.330 ms.
The `rs_draw_rings` scope averaged 40.021 ms per draw.

### Mid-show readout (frames 449–480)

```text
frame                             36.591 ms  21.9545 Mcyc 100.0% x1
  pov_preserve_half               141.43 us    84.86 kcyc   0.4% x1
  rs_draw_rings                   36.279 ms  21.7675 Mcyc  99.1% x1
    rs_ring_scan                  35.248 ms  21.1485 Mcyc  96.3% x76
  rs_timeline_step                 71.77 us    43.06 kcyc   0.2% x1
  canvas_clear                     86.46 us    51.87 kcyc   0.2% x1
  canvas_buffer_wait                1.23 us     0.74 kcyc   0.0% x1
```

Wall min/mean/max was 30.402/36.590/42.502 ms.
Render peaked at 42.501 ms and averaged 36.590 ms.
The `rs_draw_rings` scope averaged 36.279 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.006168 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.526 / 1.682 / 21.950 us   3.10%
  isr_pack            2304.0/s 4.535 / 6.885 / 10.338 us   1.59%
  isr_dma_submit      2304.0/s 0.576 / 0.929 / 1.738 us   0.21%
```

The inclusive wake share leaves about 60.56 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `rs_draw_rings` averaged 37.582 ms per draw (99.18% of root cycles).
2. `rs_ring_scan` averaged 36.547 ms per draw (96.45% of root cycles).
3. `pov_preserve_half` averaged 0.140 ms per draw (0.37% of root cycles).
4. `canvas_clear` averaged 0.086 ms per draw (0.23% of root cycles).
5. `rs_timeline_step` averaged 0.071 ms per draw (0.19% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/ringspin_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
