# Involution on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It replaces the previous canonical capture in `profile_involution_teensy_2026-12-13.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Involution profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/involution_ship.log`. Raw log mtime 2026-12-17 20:37, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `46b1e38ea9eb9eccd279dc688ca94fec08a4051b3a78a6d8564184b54e6fb1c9` |
| Profile ELF | `d474cf18c08099e777d0289cab4c1a13ea37c9bd4230bd3ef3fe70a7e4c4970f` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:130608, data:161112, headers:8312   free for files:1731584 / RAM1: variables:314208, code:30952, padding:1816   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 33–64, the root measured 871,605,149 cycles at 600 MHz against 1,452,674 µs of measured wall time. The difference was 0.86 ppm.

## Frame cadence

**Live peak 46.064 ms at frame 10**. Render averaged 45.165 ms with 0 spills over 949 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 82.967 ms to render and 82.970 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.418857 s and 60.418728 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–950. The full playlist handoff was outside the standalone measurement. Frames 951–960 sit inside the completion uncertainty. They peaked at 44.914 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 46.064, spilled 🟢 0/949 (0.00%).

README setup frame 1: 82.967 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 33–64)

```text
frame                             45.396 ms  27.2377 Mcyc 100.0% x1
  pov_preserve_half               136.94 us    82.17 kcyc   0.3% x1
  fx_shader_draw                  44.713 ms  26.8278 Mcyc  98.5% x1
    fx_prepare_column              1.599 ms   959.13 kcyc   3.5% x144
  fx_palette_base_bake             84.11 us    50.47 kcyc   0.2% x1
  fx_prepare_frame                 57.44 us    34.47 kcyc   0.1% x1
  fx_advance                       37.91 us    22.74 kcyc   0.1% x1
  fx_timeline_step                 82.01 us    49.20 kcyc   0.2% x1
  canvas_clear                     89.19 us    53.51 kcyc   0.2% x1
  canvas_buffer_wait                1.24 us     0.75 kcyc   0.0% x1
```

Wall min/mean/max was 44.807/45.396/45.943 ms.
Render peaked at 45.942 ms and averaged 45.395 ms.
The `fx_shader_draw` scope averaged 44.713 ms per draw.

### Mid-show readout (frames 481–512)

```text
frame                             45.049 ms  27.0292 Mcyc 100.0% x1
  pov_preserve_half               136.83 us    82.10 kcyc   0.3% x1
  fx_shader_draw                  44.367 ms  26.6205 Mcyc  98.5% x1
    fx_prepare_column              1.724 ms   1.0342 Mcyc   3.8% x144
  fx_palette_base_bake             81.44 us    48.86 kcyc   0.2% x1
  fx_prepare_frame                 57.90 us    34.74 kcyc   0.1% x1
  fx_advance                       36.85 us    22.11 kcyc   0.1% x1
  fx_timeline_step                 81.03 us    48.62 kcyc   0.2% x1
  canvas_clear                     89.33 us    53.60 kcyc   0.2% x1
  canvas_buffer_wait                1.17 us     0.70 kcyc   0.0% x1
```

Wall min/mean/max was 44.823/45.048/45.258 ms.
Render peaked at 45.257 ms and averaged 45.048 ms.
The `fx_shader_draw` scope averaged 44.367 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 55.999235 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.515 / 1.792 / 25.831 us   3.30%
  isr_pack            2304.0/s 6.005 / 7.572 / 10.446 us   1.74%
  isr_dma_submit      2304.0/s 0.580 / 0.937 / 9.716 us   0.22%
```

The inclusive wake share leaves about 60.44 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 44.469 ms per draw (98.48% of root cycles).
2. `fx_prepare_column` averaged 1.700 ms per draw (3.77% of root cycles).
3. `pov_preserve_half` averaged 0.138 ms per draw (0.31% of root cycles).
4. `canvas_clear` averaged 0.089 ms per draw (0.20% of root cycles).
5. `fx_timeline_step` averaged 0.082 ms per draw (0.18% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/involution_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
