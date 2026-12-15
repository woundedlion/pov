# RiverStones on-device profile — Teensy 4.0, segmented mode (2026-12-15, **-O3**)

**RiverStones peaked at 53.942 ms during the morph.** Both presets held 16 fps with zero spills across 1,669 confirmed live frames. The [shipping report](../shipping/profile_riverstones_teensy_2026-12-14.md) covers the same source revision and board.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410) at 600 MHz, flywheel and DMA interrupts active |
| Image | `profile_o3`. Global `-O3` replaces `-Os`. The single-effect reference uses newlib-nano and the same fast-math flags as shipping. |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master, synchronized |
| Effect | RiverStones 288×144, single-entry playlist, source `fa4bef43e1984e9338852ba5fd8022352f6d7792` |
| Method | `HS_PROFILE`, 16-frame windows, 109 s acquisition. Frame 1 is setup. Live frames 2–1670 and complete live windows 17–1664 supply separate statistics. |
| Reproduce | `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh RiverStones profile_o3 109 16` |

Captured 2026-12-15 08:01, America/Los_Angeles (raw log mtime). The raw file `build/prof/riverstones_fa4bef43e_o3.log` has SHA-256 `6152673082b9687a277b7916c1b1781f99dc65c64572fa5971d7cf9363222a5d`. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`.

**Single-effect profile image**

`FLASH: code:170096, data:158080, headers:8720 free for files:1694720 / RAM1: variables:314112, code:45960, padding:19576 free for local variables:144640 / RAM2: variables:520064 free for malloc/new:4224`.

**Shipping Phantasm image**

`FLASH: code:1330672, data:447604, headers:8580 free for files:244760 / RAM1: variables:313760, code:174632, padding:21976 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `b82f657d3c85707be00a320fec25d19d32da6d1e689dfd48e5df37f2cb2be389`. Shipping Phantasm ELF SHA-256 `44f3f00d4fc55b6b15823f42496c855aaae996c4313cf2a9985be2124a1882d0`.

**Exactness cross-check.** `tools/parse_profile.py` validated all 107 windows. At frames 1009–1024, the root counter recorded 511,892,730 cycles. Dividing by 600 gives 853,154.55 µs against 853,153 µs of wall time, a difference of **1.8 ppm**.

## Frame cadence

**Peak live render was 53.942 ms on frame 1026**, during the transition to `river-stones-2`. All 1,669 confirmed live frames fit the 62.5 ms budget at 16 fps. Mean render was 48.033 ms. The worst frame left **8.558 ms** of headroom.

**Setup frame 1** took 66.252 ms to render (66.252 ms wall). It primes both arm halves before publication. Subsequent frames draw one 144×72 quadrant. Render time excludes `canvas_buffer_wait`, the idle time until the next display flip.

| Live phase | Frames | Mean render ms | Peak render ms | Peak frame | Spilled |
|---|---:|---:|---:|---:|---:|
| river-stones | 2–599 | 47.517 | 52.634 | 197 | 0/598 |
| Morph | 600–1079 | 50.303 | 53.942 | 1026 | 0/480 |
| river-stones-2 | 1080–1670 | 46.713 | 53.762 | 1164 | 0/591 |

**Show boundary.** `show(RiverStones)` schedules 1,680 frames at 16 fps, or 105 seconds. The first window’s elapsed time and subsequent ISR intervals bracket the cutoff at 104.419861 s (frame 1664) and 105.423951 s (frame 1680). Per-frame wall times bound completion from both ends. Frames 1671–1676 have uncertain membership. Their largest render was 46.497 ms. We exclude those frames and the remaining acquisition tail through frame 1720 from live statistics. The harness did not measure a full-playlist handoff.

Across 103 complete live windows, `fx_shader_draw` averaged 42.007 ms/frame and reached its highest window mean of 47.078 ms/frame at frames 1009–1024. The first and boundary windows contribute individual confirmed live frames to cadence only.

README cells: peak 🟢 53.942 (2), spilled 🟢 0/1669 (0.00%).

README setup frame 1: 66.252 ms.

## Phase-by-phase readout

The two presets each have a 600-frame dwell. The `Preset: 2/2` marker precedes frame 600 and starts the 480-frame sinusoidal interpolation. The reverse marker at frame 1679 falls outside the show. Phase trees average complete windows wholly within each regime.

### Held presets (frames 17–592 and 1089–1664)

```
frame                   47.233 ms 28.340 Mcyc 100.0%
  pov_preserve_half     137.83 us  82.70 kcyc   0.3% x1 137.83 us/call
  fx_shader_draw        41.193 ms 24.716 Mcyc  87.2%
    fx_prepare_column   827.11 us 496.27 kcyc   1.8% x144 5.74 us/call
  fx_prepare_frame       5.330 ms  3.198 Mcyc  11.3% x1 5330.15 us/call
  fx_advance             58.05 us  34.83 kcyc   0.1% x1 58.05 us/call
  fx_timeline_step      156.93 us  94.16 kcyc   0.3% x1 156.93 us/call
  canvas_clear           90.13 us  54.08 kcyc   0.2% x1 90.13 us/call
  canvas_buffer_wait      0.76 us     458 cyc   0.0% x1 0.76 us/call
```

Wall min/mean/max was 41.105/47.233/53.762 ms. The shader averaged 41.193 ms per frame across the holds. Column preparation accounted for 0.827 ms of that time.

### Morph (frames 609–1072)

```
frame                   50.376 ms 30.226 Mcyc 100.0%
  pov_preserve_half     136.68 us  82.01 kcyc   0.3% x1 136.68 us/call
  fx_shader_draw        44.131 ms 26.479 Mcyc  87.6%
    fx_prepare_column    1.320 ms 791.98 kcyc   2.6% x144 9.17 us/call
  fx_prepare_frame       5.342 ms  3.205 Mcyc  10.6% x1 5341.98 us/call
  fx_advance             58.96 us  35.38 kcyc   0.1% x1 58.96 us/call
  fx_timeline_step      325.39 us 195.23 kcyc   0.6% x1 325.39 us/call
  canvas_clear           90.43 us  54.26 kcyc   0.2% x1 90.43 us/call
  canvas_buffer_wait      0.24 us     143 cyc   0.0% x1 0.24 us/call
```

Wall min/mean/max was 45.494/50.376/53.942 ms. The morph samples both endpoint fields. Compared with the holds, shader work rose by 2.938 ms/frame, including 0.493 ms more for column preparation.

### Per-preset table

Both presets sustained 16 fps in their clean hold windows. Rows rank by mean shader time over complete hold windows. Hold peaks use all confirmed hold frames. The index includes the outgoing morph in the first preset's cadence bucket.

| # | Preset | Clean frames (windows) | Blended px/f | `fx_shader_draw` ms | Mean render ms | Hold peak ms | fps |
|---|---|---:|---:|---:|---:|---:|---:|
| 1 | river-stones | 17–592 (36) | — | 41.667 | 47.696 | 52.634 | 16 |
| 2 | river-stones-2 | 1089–1664 (36) | — | 40.718 | 46.768 | 53.762 | 16 |

### Per-pixel figures

Each quadrant contains 10,368 output pixels. The shader used 2,383.8 cycles per output pixel during holds and 2,553.9 during the morph, including column setup. There is no `filter_blend` count from which to infer blend coverage or cycles per blend.

## Column-ISR / DMA marshaling cost

The window containing the peak (frames 1025–1040) spans 998,859 µs between ISR snapshots. Rows show calls per frame, minimum/mean/maximum duration per call and CPU share.

```
isr_wake           1150.81/frame  0.228/1.515/26.333 us  2.79% CPU
  isr_pack          143.81/frame  6.358/7.440/10.181 us  1.71% CPU
  isr_dma_submit    143.81/frame  0.666/0.906/1.488 us  0.20% CPU
```

- Packing averaged 7.440 µs per column and DMA submission averaged 0.906 µs.
- The 600-byte column takes 200 µs of raw wire time at 24 MHz within the 230 µs strobed transfer budget. SPI transfer overlaps foreground rendering.
- Inclusive `isr_wake` used 2.79% of CPU, leaving 60.756 ms per display window outside the flywheel ISR. Pack and submit are nested in wake. Render times already include interruptions. Both holds and the morph meet cadence without further speedup. DMA completion and other interrupts have no separate counters.

## Summary ranking

1. `fx_shader_draw` averaged 42.007 ms/frame (87.3% of wall time).
2. `fx_prepare_frame` averaged 5.333 ms/frame (11.1% of wall time).
3. `fx_prepare_column` averaged 0.971 ms/frame (2.0% of wall time).

Column preparation is included in shader draw. The figures cover frames 17–1664. No comparable native or WASM timing was collected for this device run.

## Caveats

- The cycle counter runs through interrupts. Profiling adds overhead, especially for per-pixel scopes.
- `filter_blend` attaches to the first parent that enters it and can disappear when that parent is inactive.
- Global optimization applies to the entire reference image. The full roster does not fit that configuration.
- The capture used a clean checkout, normal preset order, authored timing and the default epoch. No dwell compression was enabled.

## Harness

`targets/Profile/Profile.ino` used `HS_PROFILE_TARGET=RiverStones` and `HS_PROFILE_WINDOW=16`. `just profile RiverStones` runs the default shipping capture. The command in Setup reproduces this acquisition with `HS_PROFILE_TREE` set to the recorded checkout.

## global -O3 vs selective -O3

| Metric | Shipping | Global -O3 |
|---|---:|---:|
| Peak live render | 56.479 ms | 53.942 ms |
| Mean live render | 49.466 ms | 48.033 ms |
| Setup render | 68.503 ms | 66.252 ms |
| Spills | 0/1670 | 0/1669 |
| FLASH code | 133,160 B | 170,096 B |
| ITCM code | 32,568 B | 45,960 B |

Peak speedup is **1.047×** (56.479 ÷ 53.942 ms). Both images held 16 fps. Global optimization adds 36,936 B of FLASH code and 13,392 B of ITCM code to the single-effect profile image. The two reports share one production Phantasm ELF.
