# Comets on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

Point-in-time snapshot of the 120-second Phantasm slot. Replaces `profile_comets_teensy_2026-12-16.md`. The local raw capture is `build/prof/20261216-review/comets_ship.log`.

## Setup

| Item | Configuration |
|:---|:---|
| Hardware | Teensy 4.0 on COM4 (serial 6362390), 600 MHz |
| Image | Shipping `profile` environment, `-Os` with selective `HS_O3`, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, synchronized segment 0 master, flywheel and DMA interrupts enabled |
| Effect | Comets at 288×144 in a single-entry playlist |
| Method | `HS_PROFILE` cycle counters, 16 frames per dump, 123 s acquisition request |
| Reproduce | `HS_PROFILE_TREE=<checkout> HS_TEENSY_PORT=COM4 bash tools/profile_one.sh Comets profile 123 16` |

Raw log mtime 2026-12-16 07:39, America/Los_Angeles. The capture used a clean checkout of `14208d2277cdf730914f3ea92aff296073d60e3c` with `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `26070c75fb416d5239ab0df1f5654c61a05f6042dfc791829c25f05b1dd5a0ca`.

The earlier capture and the final build produced byte-identical flash images for this effect. For reproduction, use the landed source. The measured Intel HEX matches `dee4430d0f19315ede63deb023070c2cc75fcfb1` at SHA-256 `827da0a0bd5a7fec5f9f23b0bd3a93168b657756629bb8c7a98f57be126f8a89`.

Capture profile ELF SHA-256 `617f20d7e365e531950210f966a372681ff22f2f4977a833340c6090730801c1`. Capture Phantasm ELF SHA-256 `d0830cff57dbea730b2dad25d5a8421d480d66a9c21664481816dc41ebaf07c1`.

Final profile ELF SHA-256 `5e21cccd21c8af9503519e4c0422df77f688e6decf748ea5e6666d5dbbe106b9`. Final Phantasm ELF SHA-256 `d974b8b906248da47c13c5d84b47819540d3440114143fe6b32240bfc56d67ad`.

Profile image size (bytes) · `FLASH: code:83920, data:148728, headers:9016 free:1789952 / RAM1: variables:313984, code:27064, padding:5704 free:177536 / RAM2: variables:520064 free:4224`.

Shipping Phantasm image size (bytes) · `FLASH: code:1346496, data:449736, headers:9056 free:226328 / RAM1: variables:313760, code:176120, padding:20488 free:13920 / RAM2: variables:520064 free:4224`.

**Exactness cross-check.** In frames 513–528, the root counter measured 219,679,811 cycles. At 600 MHz this gives 366,133.02 µs against the wall sum of 366,133 µs (+0.05 ppm). The capture passed `tools/parse_profile.py validate`.

## Frame cadence

**Live peak 30.311 ms** at frame 647 in preset 5. **0/1,903 live frames spilled**. At 480 RPM the half-turn deadline is 62.5 ms, leaving 32.189 ms at the peak. All live phases fit 16 fps. The driver covers one 10,368-pixel quadrant. The buffer wait is synchronization idle and is excluded from render.

Setup frame 1 took 0.862 ms render and 0.863 ms wall. The live mean was 15.306 ms. The highest mean across complete live windows was 22.880 ms.

The shipping ELF assigns 960 revolutions (120 s). The 121 complete raw dumps cover 121.387718 s, including 1.387718 s beyond the slot. The elapsed clock starts at effect construction. Each ISR snapshot interval includes the preceding dump overhead. In the dump crossing the deadline, subtracting subsequent draws from its end gives an upper bound on each completion time. Summing draws forward from the previous snapshot gives a lower bound. Both bounds allow 1 µs per draw for clock rounding. The single-effect harness does not record a live playlist handoff.

Frames 2–1904 are confirmed live. Frames 1905–1920 have uncertain membership (16.349 ms peak, zero spills). Frames 1921–1936 fall after the cutoff. The ranked count excludes all uncertain frames and later padding. Including those frames would leave the peak and spill count unchanged. Counter analysis uses the first 119 complete dumps through frame 1904. The final 9 undumped rows are outside the slot.

README cells: peak 🟢 30.311 (12), spilled 🟢 0/1903 (0.00%).

README setup frame 1: 0.862 ms.

The December 13 report recorded a live peak of 30.297 ms and setup of 0.897 ms. This capture changed those values by +0.014 ms and -0.035 ms respectively. The comparison spans source revisions and can include board variation.

## Phase-by-phase readout

Twelve Lissajous paths switch with a snap every 160 frames. Each covers two default motion cycles. Trail cost varies as the projected path changes. The trees follow the logged nesting. Columns give time per draw, cycles per draw (k = thousand, M = million), share of the root, calls per draw and time per call. Parent counters include their children.

### Entry and setup (frames 1–16)

```text
frame                          2.140ms  1.28M 100.0%
  pov_preserve_half           141.23µs  84.7k   6.6% ×0.94 151µs
  cm_draw_trail                1.756ms  1.05M  82.1% ×1 1.76e+03µs
  cm_wipe_rebake                0.12µs     69   0.0% ×1 0.115µs
  cm_timeline_step            108.49µs  65.1k   5.1% ×1 108µs
  canvas_clear                100.39µs  60.2k   4.7% ×1 100µs
  canvas_buffer_wait            3.00µs   1.8k   0.1% ×1 3µs
```

Wall min/mean/max was 0.863 / 2.140 / 3.046 ms. Render averaged 2.138 ms, with 1.756 ms in `cm_draw_trail`. Only the first draw is setup. The other draws in this dump count toward the live result.

### Live peak in preset 5 (frames 641–656)

```text
frame                         22.325ms 13.39M 100.0%
  pov_preserve_half           138.11µs  82.9k   0.6% ×1 138µs
  cm_draw_trail               19.999ms 12.00M  89.6% ×1 2e+04µs
  cm_wipe_rebake               1.909ms  1.15M   8.6% ×1 1.91e+03µs
  cm_timeline_step            152.76µs  91.7k   0.7% ×1 153µs
  canvas_clear                 93.53µs  56.1k   0.4% ×1 93.5µs
  canvas_buffer_wait            2.90µs   1.7k   0.0% ×1 2.9µs
```

Wall min/mean/max was 12.444 / 22.325 / 30.313 ms. Render averaged 22.322 ms, with 19.999 ms in `cm_draw_trail`. The peak draw ran 7.989 ms above this window’s mean. Preset 5 has the highest individual frame, while preset 4 has the most expensive sustained trail window.

### Most expensive qualifying window for preset 4 (frames 513–528)

```text
frame                         22.883ms 13.73M 100.0%
  pov_preserve_half           137.73µs  82.6k   0.6% ×1 138µs
  cm_draw_trail               20.532ms 12.32M  89.7% ×1 2.05e+04µs
  cm_wipe_rebake               1.922ms  1.15M   8.4% ×1 1.92e+03µs
  cm_timeline_step            168.08µs 100.8k   0.7% ×1 168µs
  canvas_clear                 91.14µs  54.7k   0.4% ×1 91.1µs
  canvas_buffer_wait            3.50µs   2.1k   0.0% ×1 3.5µs
```

Wall min/mean/max was 20.851 / 22.883 / 25.147 ms. Render averaged 22.880 ms, with 20.532 ms in `cm_draw_trail`. This mean exceeds that of the peak frame’s dump by 0.558 ms.

### Transition from preset 4 to preset 5 (frames 625–640)

```text
frame                         20.316ms 12.19M 100.0%
  pov_preserve_half           141.44µs  84.9k   0.7% ×1 141µs
  cm_draw_trail               19.886ms 11.93M  97.9% ×1 1.99e+04µs
  cm_wipe_rebake                0.11µs     67   0.0% ×1 0.112µs
  cm_timeline_step            156.70µs  94.0k   0.8% ×1 157µs
  canvas_clear                 93.42µs  56.1k   0.5% ×1 93.4µs
  canvas_buffer_wait            3.10µs   1.9k   0.0% ×1 3.1µs
```

Wall min/mean/max was 18.310 / 20.316 / 23.885 ms. Render averaged 20.313 ms, with 19.886 ms in `cm_draw_trail`. This dump spans an ownership change and contributes to the live result only.

### Per-preset table

A qualifying dump stays within one path and clears the first and last frames of the visit. The path parameters give the two authored Lissajous frequencies. Each row uses the most expensive complete, single-owner window by `cm_draw_trail`. Scope and render are window means per frame. Peaks, cadence and spill counts include all confirmed live frames under the serial marker, including transitions. The 12 owner peaks range from 14.846 to 30.311 ms.

| Owner | m1 / m2 | Windows | Frames | Blends/f | `cm_draw_trail` ms | Render ms | Peak ms | Peak frame | fps | Spilled |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 46.62 / 62.16 | 9 | 513–528 | — | 20.532 | 22.880 | 26.208 | 618 | 16 | 0/160 |
| 10 | 11.67 / 14.58 | 9 | 1489–1504 | — | 20.197 | 20.614 | 27.195 | 1488 | 16 | 0/160 |
| 12 | 10.94 / 8.75 | 8 | 1857–1872 | — | 20.025 | 20.437 | 23.386 | 1761 | 16 | 0/145 |
| 5 | 46.26 / 69.39 | 9 | 641–656 | — | 19.999 | 22.322 | 30.311 | 647 | 16 | 0/160 |
| 2 | 6.06 / 1.0 | 9 | 289–304 | — | 19.582 | 19.989 | 25.020 | 296 | 16 | 0/160 |
| 8 | 7.66 / 6.38 | 9 | 1233–1248 | — | 19.400 | 19.815 | 22.379 | 1246 | 16 | 0/160 |
| 9 | 8.75 / 5.0 | 9 | 1313–1328 | — | 19.026 | 21.383 | 25.723 | 1317 | 16 | 0/160 |
| 11 | 11.67 / 8.75 | 9 | 1633–1648 | — | 18.036 | 20.377 | 27.348 | 1622 | 16 | 0/160 |
| 6 | 19.44 / 9.72 | 9 | 801–816 | — | 15.037 | 17.283 | 21.017 | 820 | 16 | 0/160 |
| 3 | 6.02 / 4.01 | 9 | 433–448 | — | 14.894 | 15.288 | 19.093 | 322 | 16 | 0/160 |
| 7 | 8.51 / 17.01 | 9 | 1089–1104 | — | 12.572 | 12.964 | 15.791 | 1097 | 16 | 0/160 |
| 1 | 1.06 / 1.06 | 8 | 113–128 | — | 12.182 | 12.553 | 14.846 | 154 | 16 | 0/158 |

### Per-pixel figures

The peak frame’s window (641–656) averaged 1157.4 cycles in `cm_draw_trail` per quadrant pixel. This normalizes by image area. No `filter_blend` count was emitted, so blended pixels per frame, cycles per blend and scan cycles per blended pixel are unavailable.

## Column-ISR / DMA marshaling cost

The 119 complete dumps cover 119.390655 s on the ISR clock. Rates and CPU shares use that interval. Means use the logged total microseconds and call counts.

```text
Counter             Calls/s   Min/mean/max µs          CPU
isr_wake            18433.2   0.465/1.458/27.445       2.69%
  isr_pack           2294.4   4.535/5.445/13.460       1.25%
  isr_dma_submit     2294.4   0.580/0.941/13.053       0.22%
```

The inclusive flywheel interrupt uses 2.69% of the CPU. Packing (1.25%) and DMA submission (0.22%) run inside it. Submission starts an asynchronous transfer with a 230 µs wire budget for a 600-byte strobed column at 24 MHz. DMA completion and other interrupts have no separate counters.

At that average wake share, about 60.82 ms remains for other work per display interval. The measured render times already include interrupts. Every live phase meets 62.5 ms without a speedup.

## Summary ranking

The largest inclusive costs in the peak frame’s window (641–656) are listed below. Nested rows overlap.

1. `cm_draw_trail` took 19.999 ms per frame (89.58%).
2. `cm_wipe_rebake` took 1.909 ms per frame (8.55%).
3. `cm_timeline_step` took 0.153 ms per frame (0.68%).

## Caveats

- CYCCNT runs during interrupts, so foreground timings include ISR time.
- A blend counter can attach to its first active parent and disappear under an inactive branch. An absent count does not imply zero blends. No extra per-pixel probes were enabled.
- The trail uses the shared Scan kernels for point coverage and column sampling. The palette wipe is timed separately.
- Timing follows the authored schedule with no dwell compression or forced order. All live transitions remain in the frame counts.

## Harness

`targets/Profile/Profile.ino` selects `HS_PROFILE_TARGET=Comets` and `HS_PROFILE_WINDOW=16`. `just profile Comets` starts a standard capture. Use the Setup command for the acquisition length and window used here.
