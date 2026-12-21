# GSReactionDiffusion on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh GSReactionDiffusion profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/gsreactiondiffusion_ship.log`. Raw log mtime 2026-12-17 19:43, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `d624a406e833cc3913cbdf7b6f33b399148eb59d70329f4da2f7ba8acc79bed7` |
| Profile ELF | `b13b82a58e1dff648eb53b6e15e3ab2480a2f4af2146d78515ba5873dfbfbfe2` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:82848, data:249340, headers:8804   free for files:1690624 / RAM1: variables:314272, code:18952, padding:13816   free for local variables:177248 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 801–832, the root measured 896,541,070 cycles at 600 MHz against 1,494,232 µs of measured wall time. The difference was 2.09 ppm.

## Frame cadence

**Live peak 47.292 ms at frame 816**. Render averaged 38.958 ms with 0 spills over 945 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 24.684 ms to render and 24.684 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.400489 s and 60.403679 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–946. The full playlist handoff was outside the standalone measurement. Frames 947–960 sit inside the completion uncertainty. They peaked at 32.506 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 47.292, spilled 🟢 0/945 (0.00%).

README setup frame 1: 24.684 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 801–832)

```text
frame                             46.695 ms  28.0169 Mcyc 100.0% x1
  pov_preserve_half               132.17 us    79.30 kcyc   0.3% x1
  grd_render                      46.387 ms  27.8323 Mcyc  99.3% x1
    grd_shader_draw               27.643 ms  16.5856 Mcyc  59.2% x6
    grd_cull_flags                726.24 us   435.74 kcyc   1.6% x6
    grd_publish                    4.696 ms   2.8177 Mcyc  10.1% x6
    grd_physics                    5.184 ms   3.1106 Mcyc  11.1% x6
    grd_pigment                    4.232 ms   2.5391 Mcyc   9.1% x1
    rd_lattice_basis              103.31 us    61.99 kcyc   0.2% x1
    grd_color_noise                2.312 ms   1.3871 Mcyc   5.0% x1
  rd_timeline_step                 48.95 us    29.37 kcyc   0.1% x1
  canvas_clear                     88.95 us    53.37 kcyc   0.2% x1
  canvas_buffer_wait                0.77 us     0.46 kcyc   0.0% x1
```

Wall min/mean/max was 45.408/46.694/47.292 ms.
Render peaked at 47.292 ms and averaged 46.695 ms.
The `grd_render` scope averaged 46.387 ms per draw.

### Mid-show readout (frames 449–480)

```text
frame                             27.801 ms  16.6807 Mcyc 100.0% x1
  pov_preserve_half               136.66 us    82.00 kcyc   0.5% x1
  grd_render                      27.493 ms  16.4956 Mcyc  98.9% x1
    grd_shader_draw               11.378 ms   6.8269 Mcyc  40.9% x5.66
    grd_cull_flags                680.88 us   408.53 kcyc   2.4% x5.66
    grd_publish                    2.981 ms   1.7885 Mcyc  10.7% x5.62
    grd_physics                    5.007 ms   3.0044 Mcyc  18.0% x5.81
    grd_pigment                    3.045 ms   1.8268 Mcyc  11.0% x0.969
    rd_lattice_basis              100.61 us    60.36 kcyc   0.4% x1
    grd_color_noise                2.304 ms   1.3824 Mcyc   8.3% x1
  rd_timeline_step                 45.35 us    27.21 kcyc   0.2% x1
  canvas_clear                     89.31 us    53.59 kcyc   0.3% x1
  canvas_buffer_wait                0.80 us     0.48 kcyc   0.0% x1
grd_color_palette                 463.44 us   278.06 kcyc   1.7% x0.188
grd_seed_reaction                 406.77 us   244.06 kcyc   1.5% x0.0625
```

Wall min/mean/max was 18.020/27.801/38.529 ms.
Render peaked at 38.529 ms and averaged 27.801 ms.
The `grd_render` scope averaged 27.493 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 55.999799 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.478 / 1.686 / 23.525 us   3.11%
  isr_pack            2304.0/s 4.535 / 6.805 / 21.050 us   1.57%
  isr_dma_submit      2304.0/s 0.578 / 0.958 / 11.891 us   0.22%
```

The inclusive wake share leaves about 60.56 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `grd_render` averaged 39.347 ms per draw (99.23% of root cycles).
2. `grd_shader_draw` averaged 23.469 ms per draw (59.19% of root cycles).
3. `grd_physics` averaged 5.166 ms per draw (13.03% of root cycles).
4. `grd_pigment` averaged 4.036 ms per draw (10.18% of root cycles).
5. `grd_publish` averaged 2.555 ms per draw (6.44% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/gsreactiondiffusion_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
