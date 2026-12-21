# MermaidSkin on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh MermaidSkin profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/mermaidskin_ship.log`. Raw log mtime 2026-12-17 19:40, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `6fa38fc0b7ef455c7142db9ee52282ac3e4521167953e74e353565a45abff9d0` |
| Profile ELF | `36fbfde09fb2e0f82f32643f6338b8ecc65d3ca8895c3e0efd13440ffaff06dc` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:110592, data:152600, headers:9192   free for files:1759232 / RAM1: variables:314208, code:32760, padding:8   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 225–256, the root measured 811,027,423 cycles at 600 MHz against 1,351,715 µs of measured wall time. The difference was 1.94 ppm.

## Frame cadence

**Live peak 47.346 ms at frame 249**. Render averaged 39.278 ms with 0 spills over 948 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 72.030 ms to render and 72.031 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.415312 s and 60.415940 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–949. The full playlist handoff was outside the standalone measurement. Frames 950–960 sit inside the completion uncertainty. They peaked at 41.979 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 47.346, spilled 🟢 0/948 (0.00%).

README setup frame 1: 72.030 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 225–256)

```text
frame                             42.241 ms  25.3446 Mcyc 100.0% x1
  pov_preserve_half               141.82 us    85.09 kcyc   0.3% x1
  fx_shader_draw                  35.456 ms  21.2735 Mcyc  83.9% x1
    fx_prepare_column             621.95 us   373.17 kcyc   1.5% x144
  fx_palette_base_bake             2.228 ms   1.3366 Mcyc   5.3% x1
    fx_palette_rgb_bake            2.100 ms   1.2603 Mcyc   5.0% x1
  fx_prepare_frame                 3.207 ms   1.9244 Mcyc   7.6% x1
  fx_advance                      877.55 us   526.53 kcyc   2.1% x1
    palette_cycle_step            836.53 us   501.92 kcyc   2.0% x1
  fx_timeline_step                102.81 us    61.69 kcyc   0.2% x1
  canvas_clear                     89.56 us    53.73 kcyc   0.2% x1
  canvas_buffer_wait                2.51 us     1.51 kcyc   0.0% x1
```

Wall min/mean/max was 39.859/42.241/47.347 ms.
Render peaked at 47.346 ms and averaged 42.239 ms.
The `fx_shader_draw` scope averaged 35.456 ms per draw.

### Mid-show readout (frames 481–512)

```text
frame                             37.849 ms  22.7093 Mcyc 100.0% x1
  pov_preserve_half               141.11 us    84.66 kcyc   0.4% x1
  fx_shader_draw                  32.787 ms  19.6720 Mcyc  86.6% x1
    fx_prepare_column             613.80 us   368.28 kcyc   1.6% x144
  fx_palette_base_bake            802.49 us   481.50 kcyc   2.1% x1
    fx_palette_rgb_bake           674.59 us   404.75 kcyc   1.8% x1
  fx_prepare_frame                 2.924 ms   1.7547 Mcyc   7.7% x1
  fx_advance                      862.92 us   517.75 kcyc   2.3% x1
    palette_cycle_step            820.48 us   492.29 kcyc   2.2% x1
  fx_timeline_step                104.78 us    62.87 kcyc   0.3% x1
  canvas_clear                     90.26 us    54.16 kcyc   0.2% x1
  canvas_buffer_wait                2.58 us     1.55 kcyc   0.0% x1
```

Wall min/mean/max was 36.681/37.848/39.059 ms.
Render peaked at 39.057 ms and averaged 37.847 ms.
The `fx_shader_draw` scope averaged 32.787 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.003687 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.505 / 1.787 / 29.138 us   3.29%
  isr_pack            2304.0/s 6.918 / 7.738 / 10.848 us   1.78%
  isr_dma_submit      2304.0/s 0.581 / 0.942 / 10.513 us   0.22%
```

The inclusive wake share leaves about 60.44 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 33.600 ms per draw (85.58% of root cycles).
2. `fx_prepare_frame` averaged 3.030 ms per draw (7.72% of root cycles).
3. `fx_palette_base_bake` averaged 1.279 ms per draw (3.26% of root cycles).
4. `fx_palette_rgb_bake` averaged 1.150 ms per draw (2.93% of root cycles).
5. `fx_advance` averaged 0.884 ms per draw (2.25% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/mermaidskin_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
