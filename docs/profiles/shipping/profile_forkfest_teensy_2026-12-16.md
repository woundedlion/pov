# ForkFest on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

Point-in-time snapshot of the 60-second Phantasm slot. Replaces `profile_forkfest_teensy_2026-12-16.md`. The local raw capture is `build/prof/20261216-review/forkfest_ship.log`.

## Setup

| Item | Configuration |
|:---|:---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), 600 MHz |
| Image | Shipping `profile` environment, `-Os` with selective `HS_O3`, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, synchronized segment 0 master, flywheel and DMA interrupts enabled |
| Effect | ForkFest at 288×144 in a single-entry playlist |
| Method | `HS_PROFILE` cycle counters, 16 frames per dump, 63 s acquisition request |
| Reproduce | `HS_PROFILE_TREE=<checkout> HS_TEENSY_PORT=COM3 bash tools/profile_one.sh ForkFest profile 63 16` |

Raw log mtime 2026-12-16 07:47, America/Los_Angeles. The capture used a clean checkout of `14208d2277cdf730914f3ea92aff296073d60e3c` with `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `2749573a67ca380c580609af7f1db3577badc31a297ca271981c8def1a3ec8f9`.

The earlier capture and the final build produced byte-identical flash images for this effect. For reproduction, use the landed source. The measured Intel HEX matches `dee4430d0f19315ede63deb023070c2cc75fcfb1` at SHA-256 `fbe35b29056f0dbc381ad9716c84877ece819e4ebde8642882d88306d6e8b8f8`.

Capture profile ELF SHA-256 `7378f848962d77908553af82cb0621bb098811ff4f46e8db7a3cd69dea063b13`. Capture Phantasm ELF SHA-256 `d0830cff57dbea730b2dad25d5a8421d480d66a9c21664481816dc41ebaf07c1`.

Final profile ELF SHA-256 `3913b81e931184ec9d2dab9acdbacb6b032447cfb46905d8463a353f51a45d93`. Final Phantasm ELF SHA-256 `d974b8b906248da47c13c5d84b47819540d3440114143fe6b32240bfc56d67ad`.

Profile image size (bytes) · `FLASH: code:244616, data:158176, headers:8856 free:1619968 / RAM1: variables:313952, code:41224, padding:24312 free:144800 / RAM2: variables:520064 free:4224`.

Shipping Phantasm image size (bytes) · `FLASH: code:1346496, data:449736, headers:9056 free:226328 / RAM1: variables:313760, code:176120, padding:20488 free:13920 / RAM2: variables:520064 free:4224`.

**Exactness cross-check.** In frames 865–880, the root counter measured 324,594,688 cycles. At 600 MHz this gives 540,991.15 µs against the wall sum of 540,992 µs (-1.58 ppm). The capture passed `tools/parse_profile.py validate`.

## Frame cadence

**Live peak 43.157 ms** at frame 871. **0/945 live frames spilled**. At 480 RPM the half-turn deadline is 62.5 ms, leaving 19.343 ms at the peak. All live phases fit 16 fps. The driver covers one 10,368-pixel quadrant. The buffer wait is synchronization idle and is excluded from render.

Setup frame 1 took 1.465 ms render and 1.466 ms wall. The live mean was 25.481 ms. The highest mean across complete live windows was 33.811 ms.

The shipping ELF assigns 480 revolutions (60 s). The 61 complete raw dumps cover 61.396649 s, including 1.396649 s beyond the slot. The elapsed clock starts at effect construction. Each ISR snapshot interval includes the preceding dump overhead. In the dump crossing the deadline, subtracting subsequent draws from its end gives an upper bound on each completion time. Summing draws forward from the previous snapshot gives a lower bound. Both bounds allow 1 µs per draw for clock rounding. The single-effect harness does not record a live playlist handoff.

Frames 2–946 are confirmed live. Frames 947–960 have uncertain membership (39.656 ms peak, zero spills). Frames 961–976 fall after the cutoff. The ranked count excludes all uncertain frames and later padding. Including those frames would leave the peak and spill count unchanged. Counter analysis uses the first 59 complete dumps through frame 944. The final 8 undumped rows are outside the slot.

README cells: peak 🟢 43.157, spilled 🟢 0/945 (0.00%).

README setup frame 1: 1.465 ms.

The December 13 report recorded a live peak of 45.168 ms and setup of 1.504 ms. This capture changed those values by -2.011 ms and -0.039 ms respectively. The comparison spans source revisions and can include board variation. A repeat on the same board with the same firmware peaked at 42.734 ms with zero live spills. The ranked row uses the first valid run. The earlier sampler build measured 42.875 ms, between the two runs. The additional logs are `ForkFest-repeat.log` and `ForkFest-subset.log` in the local capture directory.

## Phase-by-phase readout

The 60-second slot follows a single Storm run as the branch forest grows. The update and render counters separate branch work from drawing. The trees follow the logged nesting. Columns give time per draw, cycles per draw (k = thousand, M = million), share of the root, calls per draw and time per call. Parent counters include their children.

### Entry and setup (frames 1–16)

```text
frame                          3.931ms  2.36M 100.0%
  pov_preserve_half           136.39µs  81.8k   3.5% ×0.94 145µs
  ff_render                    2.461ms  1.48M  62.6% ×1 2.46e+03µs
  ff_advance                   1.180ms 708.3k  30.0% ×1 1.18e+03µs
  canvas_clear                 98.54µs  59.1k   2.5% ×1 98.5µs
  canvas_buffer_wait            1.74µs   1.0k   0.0% ×1 1.74µs
```

Wall min/mean/max was 1.307 / 3.931 / 7.222 ms. Render averaged 3.930 ms, with 1.180 ms in `ff_advance`. Only the first draw is setup. The other draws in this dump count toward the live result.

### Live peak (frames 865–880)

```text
frame                         33.812ms 20.29M 100.0%
  pov_preserve_half           139.09µs  83.5k   0.4% ×1 139µs
  ff_render                   15.522ms  9.31M  45.9% ×1 1.55e+04µs
  ff_advance                  17.998ms 10.80M  53.2% ×1 1.8e+04µs
  canvas_clear                 96.38µs  57.8k   0.3% ×1 96.4µs
  canvas_buffer_wait            1.55µs    928   0.0% ×1 1.55µs
```

Wall min/mean/max was 27.895 / 33.812 / 43.158 ms. Render averaged 33.811 ms, with 17.998 ms in `ff_advance`. The peak draw ran 9.346 ms above this window’s mean. The advance and render scopes run separately, so neither scope alone accounts for the peak.

### Last complete window (frames 929–944)

```text
frame                         26.539ms 15.92M 100.0%
  pov_preserve_half           137.93µs  82.8k   0.5% ×1 138µs
  ff_render                   13.446ms  8.07M  50.7% ×1 1.34e+04µs
  ff_advance                  12.807ms  7.68M  48.3% ×1 1.28e+04µs
  canvas_clear                 92.69µs  55.6k   0.3% ×1 92.7µs
  canvas_buffer_wait            1.58µs    950   0.0% ×1 1.58µs
```

Wall min/mean/max was 21.993 / 26.539 / 34.957 ms. Render averaged 26.538 ms, with 12.807 ms in `ff_advance`. This mean is 7.273 ms below the mean in the peak frame’s dump.

### Per-pixel figures

The peak frame’s window (865–880) averaged 898.3 cycles in `ff_render` per quadrant pixel. This normalizes by image area. No `filter_blend` count was emitted, so blended pixels per frame, cycles per blend and scan cycles per blended pixel are unavailable.

## Column-ISR / DMA marshaling cost

The 59 complete dumps cover 59.402061 s on the ISR clock. Rates and CPU shares use that interval. Means use the logged total microseconds and call counts.

```text
Counter             Calls/s   Min/mean/max µs          CPU
isr_wake            18433.2   0.465/1.452/23.158       2.68%
  isr_pack           2284.7   4.535/5.443/15.038       1.24%
  isr_dma_submit     2284.7   0.602/0.945/11.707       0.22%
```

The inclusive flywheel interrupt uses 2.68% of the CPU. Packing (1.24%) and DMA submission (0.22%) run inside it. Submission starts an asynchronous transfer with a 230 µs wire budget for a 600-byte strobed column at 24 MHz. DMA completion and other interrupts have no separate counters.

At that average wake share, about 60.83 ms remains for other work per display interval. The measured render times already include interrupts. Every live phase meets 62.5 ms without a speedup.

## Summary ranking

The largest inclusive costs in the peak frame’s window (865–880) are listed below. Nested rows overlap.

1. `ff_advance` took 17.998 ms per frame (53.23%).
2. `ff_render` took 15.522 ms per frame (45.91%).
3. `pov_preserve_half` took 0.139 ms per frame (0.41%).

## Caveats

- CYCCNT runs during interrupts, so foreground timings include ISR time.
- A blend counter can attach to its first active parent and disappear under an inactive branch. An absent count does not imply zero blends. No extra per-pixel probes were enabled.
- The branch renderer uses the optimized Scan column walk. The advance counter covers simulation work.
- Timing follows the authored schedule with no dwell compression or forced order. All live transitions remain in the frame counts.

## Harness

`targets/Profile/Profile.ino` selects `HS_PROFILE_TARGET=ForkFest` and `HS_PROFILE_WINDOW=16`. `just profile ForkFest` starts a standard capture. Use the Setup command for the acquisition length and window used here.
