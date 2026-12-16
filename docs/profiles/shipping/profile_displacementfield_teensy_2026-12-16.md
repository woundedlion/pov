# DisplacementField on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

Point-in-time snapshot of the 121-second Phantasm slot. Replaces `profile_displacementfield_teensy_2026-12-16.md`. The local raw capture is `build/prof/20261216-review/displacementfield_ship.log`.

## Setup

| Item | Configuration |
|:---|:---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), 600 MHz |
| Image | Shipping `profile` environment, `-Os` with selective `HS_O3`, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, synchronized segment 0 master, flywheel and DMA interrupts enabled |
| Effect | DisplacementField at 288×144 in a single-entry playlist |
| Method | `HS_PROFILE` cycle counters, 32 frames per dump, 125 s acquisition request |
| Reproduce | `HS_PROFILE_TREE=<checkout> HS_TEENSY_PORT=COM3 bash tools/profile_one.sh DisplacementField profile 125 32` |

Raw log mtime 2026-12-16 07:44, America/Los_Angeles. The capture used a clean checkout of `14208d2277cdf730914f3ea92aff296073d60e3c` with `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `2ba0c82a1177ff7c237403147190ce5e97039a8a89c515f84793fc28f09913e0`.

The earlier capture and the final build produced byte-identical flash images for this effect. For reproduction, use the landed source. The measured Intel HEX matches `dee4430d0f19315ede63deb023070c2cc75fcfb1` at SHA-256 `ba2d11aec188635f07c7835ef404aa601ca1dcf7f973b0bb97ab1ebe4e93e854`.

Capture profile ELF SHA-256 `f30f3d7598d01401f64b374ded72ee3fb3918a748ed5cb493aba2320137359d3`. Capture Phantasm ELF SHA-256 `d0830cff57dbea730b2dad25d5a8421d480d66a9c21664481816dc41ebaf07c1`.

Final profile ELF SHA-256 `15aa80e25f23b6412b55d40e245cd753e71cedc558b3efe9a5da0053d459a05b`. Final Phantasm ELF SHA-256 `d974b8b906248da47c13c5d84b47819540d3440114143fe6b32240bfc56d67ad`.

Profile image size (bytes) · `FLASH: code:123472, data:150984, headers:9192 free:1747968 / RAM1: variables:314432, code:25992, padding:6776 free:177088 / RAM2: variables:520064 free:4224`.

Shipping Phantasm image size (bytes) · `FLASH: code:1346496, data:449736, headers:9056 free:226328 / RAM1: variables:313760, code:176120, padding:20488 free:13920 / RAM2: variables:520064 free:4224`.

**Exactness cross-check.** In frames 737–768, the root counter measured 818,602,893 cycles. At 600 MHz this gives 1,364,338.16 µs against the wall sum of 1,364,336 µs (+1.58 ppm). The capture passed `tools/parse_profile.py validate`.

## Frame cadence

**Live peak 44.144 ms** at frame 603 in noise. **0/1,919 live frames spilled**. At 480 RPM the half-turn deadline is 62.5 ms, leaving 18.356 ms at the peak. All live phases fit 16 fps. The driver covers one 10,368-pixel quadrant. The buffer wait is synchronization idle and is excluded from render.

Setup frame 1 took 18.959 ms render and 18.959 ms wall. The live mean was 35.672 ms. The highest mean across complete live windows was 42.635 ms.

The shipping ELF assigns 968 revolutions (121 s). The 61 complete raw dumps cover 122.404850 s, including 1.404850 s beyond the slot. The elapsed clock starts at effect construction. Each ISR snapshot interval includes the preceding dump overhead. In the dump crossing the deadline, subtracting subsequent draws from its end gives an upper bound on each completion time. Summing draws forward from the previous snapshot gives a lower bound. Both bounds allow 1 µs per draw for clock rounding. The single-effect harness does not record a live playlist handoff.

Frames 2–1920 are confirmed live. Frames 1921–1940 have uncertain membership (30.775 ms peak, zero spills). Frames 1941–1952 fall after the cutoff. The ranked count excludes all uncertain frames and later padding. Including those frames would leave the peak and spill count unchanged. Counter analysis uses the first 60 complete dumps through frame 1920. The final 24 undumped rows are outside the slot.

README cells: peak 🟢 44.144 (2), spilled 🟢 0/1919 (0.00%).

README setup frame 1: 18.959 ms.

The December 13 report recorded a live peak of 43.593 ms and setup of 18.441 ms. This capture changed those values by +0.551 ms and +0.518 ms respectively. The comparison spans source revisions and can include board variation.

## Phase-by-phase readout

The noise phase ramps up for 150 frames, holds for 600 and ramps down for 150. The ball phase spawns for 900 frames before the remaining balls drain. The trees follow the logged nesting. Columns give time per draw, cycles per draw (k = thousand, M = million), share of the root, calls per draw and time per call. Parent counters include their children.

### Entry and setup (frames 1–32)

```text
frame                         29.014ms 17.41M 100.0%
  pov_preserve_half           141.01µs  84.6k   0.5% ×0.97 146µs
  df_timeline_step            28.740ms 17.24M  99.1%
    df_draw_rings             28.606ms 17.16M  98.6%
      df_fused_scan           13.998ms  8.40M  48.2% ×0.78 1.79e+04µs
      df_lut_bake              9.453ms  5.67M  32.6%
        df_hue_table_prep     322.10µs 193.3k   1.1% ×12.78 25.2µs
        df_octave_noise        6.723ms  4.03M  23.2% ×36 187µs
      df_chunk_cull           322.73µs 193.6k   1.1% ×36.75 8.78µs
      df_lut_bake             635.27µs 381.2k   2.2%
        df_hue_table_prep       9.23µs   5.5k   0.0% ×2.62 3.52µs
      df_chunk_cull           125.77µs  75.5k   0.4% ×9 14µs
      df_fused_scan            2.433ms  1.46M   8.4%
        ring_stack_table       1.737ms  1.04M   6.0% ×1.78 975µs
    animation_noise_clock       0.20µs    118   0.0% ×1 0.196µs
  canvas_clear                 96.83µs  58.1k   0.3% ×1 96.8µs
  canvas_buffer_wait            1.84µs   1.1k   0.0% ×1 1.84µs
  df_prepare_fields             1.63µs    976   0.0% ×1 1.63µs
```

Wall min/mean/max was 17.011 / 29.013 / 32.840 ms. Render averaged 29.012 ms, with 28.740 ms in `df_timeline_step`. Only the first draw is setup. The other draws in this dump count toward the live result.

### Live peak in noise (frames 577–608)

```text
ring_stack_table               1.841ms  1.10M   4.4% ×2 921µs
frame                         41.803ms 25.08M 100.0%
  pov_preserve_half           143.55µs  86.1k   0.3% ×1 144µs
  df_timeline_step            41.532ms 24.92M  99.4%
    df_draw_rings             41.374ms 24.82M  99.0%
      df_fused_scan           24.656ms 14.79M  59.0% ×1 2.47e+04µs
      df_lut_bake             14.789ms  8.87M  35.4%
        df_hue_table_prep      1.093ms 655.7k   2.6% ×21.25 51.4µs
        df_octave_noise       10.487ms  6.29M  25.1% ×42.78 245µs
      df_chunk_cull           413.69µs 248.2k   1.0% ×44.09 9.38µs
    animation_noise_clock       0.20µs    118   0.0% ×1 0.197µs
  canvas_clear                 97.84µs  58.7k   0.2% ×1 97.8µs
  canvas_buffer_wait            1.84µs   1.1k   0.0% ×1 1.84µs
  df_prepare_fields             1.71µs   1.0k   0.0% ×1 1.71µs
```

Wall min/mean/max was 39.752 / 41.803 / 44.145 ms. Render averaged 41.802 ms, with 41.532 ms in `df_timeline_step`. The peak draw ran 2.342 ms above this window’s mean. The peak falls inside the full-gain noise plateau, before the fade to balls.

### Full noise gain (frames 609–640)

```text
ring_stack_table               1.907ms  1.14M   4.5% ×2 954µs
frame                         42.420ms 25.45M 100.0%
  pov_preserve_half           145.57µs  87.3k   0.3% ×1 146µs
  df_timeline_step            42.145ms 25.29M  99.4%
    df_draw_rings             41.992ms 25.20M  99.0%
      df_fused_scan           25.135ms 15.08M  59.3% ×1 2.51e+04µs
      df_lut_bake             14.913ms  8.95M  35.2%
        df_hue_table_prep      1.145ms 687.1k   2.7% ×22.66 50.5µs
        df_octave_noise       10.523ms  6.31M  24.8% ×43.88 240µs
      df_chunk_cull           429.90µs 257.9k   1.0% ×45.75 9.4µs
    animation_noise_clock       0.20µs    118   0.0% ×1 0.197µs
  canvas_clear                 97.76µs  58.7k   0.2% ×1 97.8µs
  canvas_buffer_wait            1.84µs   1.1k   0.0% ×1 1.84µs
  df_prepare_fields             1.76µs   1.1k   0.0% ×1 1.76µs
```

Wall min/mean/max was 41.613 / 42.420 / 43.887 ms. Render averaged 42.419 ms, with 42.145 ms in `df_timeline_step`. This mean exceeds that of the peak frame’s dump by 0.617 ms.

### Ball spawning (frames 1025–1056)

```text
ring_stack_table               1.967ms  1.18M   5.5% ×2 984µs
frame                         35.986ms 21.59M 100.0%
  pov_preserve_half           144.48µs  86.7k   0.4% ×1 144µs
  df_timeline_step            35.683ms 21.41M  99.2%
    df_draw_rings             35.384ms 21.23M  98.3%
      df_fused_scan           20.396ms 12.24M  56.7% ×1 2.04e+04µs
      df_lut_bake             12.868ms  7.72M  35.8%
        df_hue_table_prep     344.60µs 206.8k   1.0% ×39.81 8.66µs
      df_chunk_cull           410.88µs 246.5k   1.1% ×45.53 9.02µs
    animation_noise_clock       0.29µs    175   0.0% ×1 0.292µs
  canvas_clear                 92.65µs  55.6k   0.3% ×1 92.7µs
  canvas_buffer_wait            1.83µs   1.1k   0.0% ×1 1.83µs
  df_prepare_fields            11.90µs   7.1k   0.0% ×1 11.9µs
```

Wall min/mean/max was 34.713 / 35.986 / 37.556 ms. Render averaged 35.985 ms, with 35.683 ms in `df_timeline_step`. This mean is 5.816 ms below the mean in the peak frame’s dump.

### Transition from noise to balls (frames 897–928)

```text
frame                         18.192ms 10.92M 100.0%
  pov_preserve_half           146.56µs  87.9k   0.8% ×1 147µs
  df_timeline_step            17.897ms 10.74M  98.4%
    df_draw_rings             17.691ms 10.61M  97.2%
      df_fused_scan           12.110ms  7.27M  66.6% ×0.88 1.38e+04µs
      df_lut_bake              2.658ms  1.59M  14.6%
        df_hue_table_prep      67.02µs  40.2k   0.4% ×9.38 7.15µs
      df_chunk_cull           112.90µs  67.7k   0.6% ×9.41 12µs
      df_lut_bake             282.89µs 169.7k   1.6%
        df_hue_table_prep       5.17µs   3.1k   0.0% ×1.5 3.45µs
      df_chunk_cull            59.37µs  35.6k   0.3% ×4.38 13.6µs
      df_fused_scan            1.230ms 738.0k   6.8%
        ring_stack_table       1.607ms 964.0k   8.8% ×1.88 857µs
    animation_noise_clock       0.23µs    138   0.0% ×1 0.23µs
  canvas_clear                 92.85µs  55.7k   0.5% ×1 92.8µs
  canvas_buffer_wait            1.83µs   1.1k   0.0% ×1 1.83µs
  df_prepare_fields             5.18µs   3.1k   0.0% ×1 5.18µs
```

Wall min/mean/max was 11.671 / 18.192 / 26.105 ms. Render averaged 18.191 ms, with 17.897 ms in `df_timeline_step`. This dump spans an ownership change and contributes to the live result only.

### Per-preset table

Noise windows use only the full-gain plateau. Ball windows cover spawning after entry. Ramps, draining and handoffs still count toward live peaks. Each row uses the most expensive complete, single-owner window by `df_timeline_step`. Scope and render are window means per frame. Peaks, cadence and spill counts include all confirmed live frames under the serial marker, including transitions. The 2 owner peaks range from 37.555 to 44.144 ms.

| Owner | Windows | Frames | Blends/f | `df_timeline_step` ms | Render ms | Peak ms | Peak frame | fps | Spilled |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| noise | 18 | 609–640 | — | 42.145 | 42.419 | 44.144 | 603 | 16 | 0/907 |
| balls | 27 | 1025–1056 | — | 35.683 | 35.985 | 37.555 | 1053 | 16 | 0/1012 |

### Per-pixel figures

The peak frame’s window (577–608) averaged 1426.8 cycles in `df_fused_scan` per quadrant pixel. This normalizes by image area. No `filter_blend` count was emitted, so blended pixels per frame, cycles per blend and scan cycles per blended pixel are unavailable.

## Column-ISR / DMA marshaling cost

The 60 complete dumps cover 120.402158 s on the ISR clock. Rates and CPU shares use that interval. Means use the logged total microseconds and call counts.

```text
Counter             Calls/s   Min/mean/max µs          CPU
isr_wake            18433.2   0.373/1.681/25.752       3.10%
  isr_pack           2294.5   4.535/7.094/10.088       1.63%
  isr_dma_submit     2294.5   0.578/0.938/12.542       0.22%
```

The inclusive flywheel interrupt uses 3.10% of the CPU. Packing (1.63%) and DMA submission (0.22%) run inside it. Submission starts an asynchronous transfer with a 230 µs wire budget for a 600-byte strobed column at 24 MHz. DMA completion and other interrupts have no separate counters.

At that average wake share, about 60.56 ms remains for other work per display interval. The measured render times already include interrupts. Every live phase meets 62.5 ms without a speedup.

## Summary ranking

The largest inclusive costs in the peak frame’s window (577–608) are listed below. Nested rows overlap.

1. `df_timeline_step` took 41.532 ms per frame (99.35%).
2. `df_draw_rings` took 41.374 ms per frame (98.97%).
3. `df_fused_scan` took 24.656 ms per frame (58.98%).

## Caveats

- CYCCNT runs during interrupts, so foreground timings include ISR time.
- A blend counter can attach to its first active parent and disappear under an inactive branch. An absent count does not imply zero blends. No extra per-pixel probes were enabled.
- The field evaluation and noise knot sampling functions use selective optimization.
- Timing follows the authored schedule with no dwell compression or forced order. All live transitions remain in the frame counts.

## Harness

`targets/Profile/Profile.ino` selects `HS_PROFILE_TARGET=DisplacementField` and `HS_PROFILE_WINDOW=32`. `just profile DisplacementField` starts a standard capture. Use the Setup command for the acquisition length and window used here.
