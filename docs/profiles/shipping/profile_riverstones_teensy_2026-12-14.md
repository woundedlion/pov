# RiverStones on-device profile — Teensy 4.0, segmented mode (2026-12-14, **selective -O3**)

**RiverStones peaked at 56.479 ms during the morph.** Both presets held 16 fps with zero spills across 1,670 confirmed live frames. This replaces `profile_riverstones_teensy_2026-12-13.md`. See the [global-O3 comparison](../O3/profile_riverstones_teensy_2026-12-15.md) for the matching reference run.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410) at 600 MHz, flywheel and DMA interrupts active |
| Image | `profile`. `-Os` with selective `-O3` in the shader scan, pullback and palette kernels, plus newlib-nano. |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master, synchronized |
| Effect | RiverStones 288×144, single-entry playlist, source `fa4bef43e1984e9338852ba5fd8022352f6d7792` |
| Method | `HS_PROFILE`, 16-frame windows, 109 s acquisition. Frame 1 is setup. Live frames 2–1671 and complete live windows 17–1664 supply separate statistics. |
| Reproduce | `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh RiverStones profile 109 16` |

Captured 2026-12-14 23:34, America/Los_Angeles (raw log mtime). The raw file `build/prof/riverstones_fa4bef43e_ship.log` has SHA-256 `803d12f61323f6fd6bacbf035c406e26b2a3473c8e26e7ede4abbdd51530ba5e`. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`.

**Single-effect profile image**

`FLASH: code:133160, data:157552, headers:8296 free for files:1732608 / RAM1: variables:314112, code:32568, padding:200 free for local variables:177408 / RAM2: variables:520064 free for malloc/new:4224`.

**Shipping Phantasm image**

`FLASH: code:1330672, data:447604, headers:8580 free for files:244760 / RAM1: variables:313760, code:174632, padding:21976 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `1f717d84fae40b4f8097136e31518bc38e9964f8b8c8e91a95de9d06695ff6d9`. Shipping Phantasm ELF SHA-256 `44f3f00d4fc55b6b15823f42496c855aaae996c4313cf2a9985be2124a1882d0`.

**Exactness cross-check.** `tools/parse_profile.py` validated all 107 windows. At frames 993–1008, the root counter recorded 533,017,464 cycles. Dividing by 600 gives 888,362.44 µs against 888,365 µs of wall time, a difference of **2.9 ppm**.

## Frame cadence

**Peak live render was 56.479 ms on frame 1014**, during the transition to `river-stones-2`. All 1,670 confirmed live frames fit the 62.5 ms budget at 16 fps. Mean render was 49.466 ms. The worst frame left **6.021 ms** of headroom.

The December 13 shipping capture peaked at 62.305 ms, leaving 0.195 ms of headroom. The new peak is 5.826 ms lower and improves on November 20’s 58.139 ms. Those historical comparisons span other source changes.

In the matched shipping comparison, `1c2ed315c` peaked at 59.607 ms and the patched `89e55b83b` peaked at 56.475 ms, both with zero spills in 1,670 frames. Mean column setup fell from 3.759 to 1.169 ms/frame. The patch saved 424 bytes of FLASH code and 224 bytes of RAM1 code. FLASH data and RAM1 variables were unchanged. The indexed repeat at `fa4bef43e` used the same profile HEX after an unrelated ribbon change. The production sizes above reflect that combined revision. The two profile HEX files share SHA-256 `53cd16b94e1f60f28053e393c57f3005901f2c645330623835215c3b675d6185`.

After `309f5282d` introduced deferred stage construction, GCC emitted eight separate stage preparation calls per column. The fix keeps in-place stage construction, inlines those calls and the endpoint sampler, and builds fallback ripples directly in column storage. Inlining only the stage calls left the transition sampler competing with the column loop and branch stubs in the two-way instruction cache. The combined shader removes that separate sampler. The capture history and disassembly point to both code generation and placement as contributors.

**Setup frame 1** took 68.503 ms to render (68.506 ms wall). It primes both arm halves before publication. Subsequent frames draw one 144×72 quadrant. Render time excludes `canvas_buffer_wait`, the idle time until the next display flip.

| Live phase | Frames | Mean render ms | Peak render ms | Peak frame | Spilled |
|---|---:|---:|---:|---:|---:|
| river-stones | 2–599 | 48.368 | 53.157 | 197 | 0/598 |
| Morph | 600–1079 | 52.913 | 56.479 | 1014 | 0/480 |
| river-stones-2 | 1080–1671 | 47.781 | 54.039 | 1164 | 0/592 |

**Show boundary.** `show(RiverStones)` schedules 1,680 frames at 16 fps, or 105 seconds. The first window’s elapsed time and subsequent ISR intervals bracket the cutoff at 104.420072 s (frame 1664) and 105.427418 s (frame 1680). Per-frame wall times bound completion from both ends. Frames 1672–1676 have uncertain membership. Their largest render was 48.181 ms. We exclude those frames and the remaining acquisition tail through frame 1720 from live statistics. The harness did not measure a full-playlist handoff.

Across 103 complete live windows, `fx_shader_draw` averaged 43.514 ms/frame and reached its highest window mean of 49.338 ms/frame at frames 993–1008. The first and boundary windows contribute individual confirmed live frames to cadence only.

README cells: peak 🟢 56.479 (2), spilled 🟢 0/1670 (0.00%).

README setup frame 1: 68.503 ms.

## Phase-by-phase readout

The two presets each have a 600-frame dwell. The `Preset: 2/2` marker precedes frame 600 and starts the 480-frame sinusoidal interpolation. The reverse marker at frame 1679 falls outside the show. Phase trees average complete windows wholly within each regime.

### Held presets (frames 17–592 and 1089–1664)

```
frame                   48.188 ms 28.913 Mcyc 100.0%
  pov_preserve_half     138.73 us  83.24 kcyc   0.3% x1 138.73 us/call
  fx_shader_draw        42.215 ms 25.329 Mcyc  87.6%
    fx_prepare_column   820.35 us 492.21 kcyc   1.7% x144 5.70 us/call
  fx_prepare_frame       5.320 ms  3.192 Mcyc  11.0% x1 5319.65 us/call
  fx_advance             83.09 us  49.85 kcyc   0.2% x1 83.09 us/call
  fx_timeline_step       92.70 us  55.62 kcyc   0.2% x1 92.70 us/call
  canvas_clear           87.20 us  52.32 kcyc   0.2% x1 87.20 us/call
  canvas_buffer_wait      0.73 us     436 cyc   0.0% x1 0.73 us/call
```

Wall min/mean/max was 42.324/48.187/54.039 ms. The shader averaged 42.215 ms per frame across the holds. Column preparation accounted for 0.820 ms of that time.

### Morph (frames 609–1072)

```
frame                   52.994 ms 31.796 Mcyc 100.0%
  pov_preserve_half     137.61 us  82.57 kcyc   0.3% x1 137.61 us/call
  fx_shader_draw        46.817 ms 28.090 Mcyc  88.3%
    fx_prepare_column    2.018 ms  1.211 Mcyc   3.8% x144 14.01 us/call
  fx_prepare_frame       5.339 ms  3.203 Mcyc  10.1% x1 5339.04 us/call
  fx_advance             95.58 us  57.35 kcyc   0.2% x1 95.58 us/call
  fx_timeline_step      233.80 us 140.28 kcyc   0.4% x1 233.80 us/call
  canvas_clear           93.97 us  56.38 kcyc   0.2% x1 93.97 us/call
  canvas_buffer_wait      0.76 us     456 cyc   0.0% x1 0.76 us/call
```

Wall min/mean/max was 48.142/52.994/56.480 ms. The morph samples both endpoint fields. Compared with the holds, shader work rose by 4.602 ms/frame, including 1.197 ms more for column preparation.

### Per-preset table

Both presets sustained 16 fps in their clean hold windows. Rows rank by mean shader time over complete hold windows. Hold peaks use all confirmed hold frames. The index includes the outgoing morph in the first preset's cadence bucket.

| # | Preset | Clean frames (windows) | Blended px/f | `fx_shader_draw` ms | Mean render ms | Hold peak ms | fps |
|---|---|---:|---:|---:|---:|---:|---:|
| 1 | river-stones | 17–592 (36) | — | 42.569 | 48.542 | 53.157 | 16 |
| 2 | river-stones-2 | 1089–1664 (36) | — | 41.862 | 47.832 | 54.039 | 16 |

### Per-pixel figures

Each quadrant contains 10,368 output pixels. The shader used 2,443.0 cycles per output pixel during holds and 2,709.3 during the morph, including column setup. There is no `filter_blend` count from which to infer blend coverage or cycles per blend.

## Column-ISR / DMA marshaling cost

The window containing the peak (frames 1009–1024) spans 999,382 µs between ISR snapshots. Rows show calls per frame, minimum/mean/maximum duration per call and CPU share.

```
isr_wake           1151.38/frame  0.505/1.800/21.498 us  3.32% CPU
  isr_pack          143.94/frame  6.605/7.620/10.168 us  1.75% CPU
  isr_dma_submit    143.94/frame  0.783/0.936/0.993 us  0.21% CPU
```

- Packing averaged 7.620 µs per column and DMA submission averaged 0.936 µs.
- The 600-byte column takes 200 µs of raw wire time at 24 MHz within the 230 µs strobed transfer budget. SPI transfer overlaps foreground rendering.
- Inclusive `isr_wake` used 3.32% of CPU, leaving 60.425 ms per display window outside the flywheel ISR. Pack and submit are nested in wake. Render times already include interruptions. Both holds and the morph meet cadence without further speedup. DMA completion and other interrupts have no separate counters.

## Summary ranking

1. `fx_shader_draw` averaged 43.514 ms/frame (87.8% of wall time).
2. `fx_prepare_frame` averaged 5.325 ms/frame (10.7% of wall time).
3. `fx_prepare_column` averaged 1.170 ms/frame (2.4% of wall time).

Column preparation is included in shader draw. The figures cover frames 17–1664. No comparable native or WASM timing was collected for this device run.

## Caveats

- The cycle counter runs through interrupts. Profiling adds overhead, especially for per-pixel scopes.
- `filter_blend` attaches to the first parent that enters it and can disappear when that parent is inactive.
- Shipping uses the selective `HS_O3` regions in the scan and pullback paths. The single-effect harness and full roster have different flash layouts.
- The capture used a clean checkout, normal preset order, authored timing and the default epoch. No dwell compression was enabled.

## Harness

`targets/Profile/Profile.ino` used `HS_PROFILE_TARGET=RiverStones` and `HS_PROFILE_WINDOW=16`. `just profile RiverStones` runs the default shipping capture. The command in Setup reproduces this acquisition with `HS_PROFILE_TREE` set to the recorded checkout.
