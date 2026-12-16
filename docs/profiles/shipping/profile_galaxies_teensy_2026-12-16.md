# Galaxies on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

Point-in-time snapshot of the 60-second Phantasm slot. Replaces `profile_galaxies_teensy_2026-12-16.md`. The local raw capture is `build/prof/20261216-review/galaxies_ship.log`.

## Setup

| Item | Configuration |
|:---|:---|
| Hardware | Teensy 4.0 on COM4 (serial 6362390), 600 MHz |
| Image | Shipping `profile` environment, `-Os` with selective `HS_O3`, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, synchronized segment 0 master, flywheel and DMA interrupts enabled |
| Effect | Galaxies at 288×144 in a single-entry playlist |
| Method | `HS_PROFILE` cycle counters, 16 frames per dump, 63 s acquisition request |
| Reproduce | `HS_PROFILE_TREE=<checkout> HS_TEENSY_PORT=COM4 bash tools/profile_one.sh Galaxies profile 63 16` |

Raw log mtime 2026-12-16 07:42, America/Los_Angeles. The capture used a clean checkout of `14208d2277cdf730914f3ea92aff296073d60e3c` with `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `ddb4f9ed8ce0644b7e580b908a2c4ca6ef5b86c055d2e313521a3c1c8aa65ab1`.

The earlier capture and the final build produced byte-identical flash images for this effect. For reproduction, use the landed source. The measured Intel HEX matches `dee4430d0f19315ede63deb023070c2cc75fcfb1` at SHA-256 `95e9f4341406957da61f8d20a4702d7555253263e35b86c6e72ab7c554822762`.

Capture profile ELF SHA-256 `59ac5b0418c3f0b7e61cb121bc2756c4677599c870391059a8c25a08e82f5daa`. Capture Phantasm ELF SHA-256 `d0830cff57dbea730b2dad25d5a8421d480d66a9c21664481816dc41ebaf07c1`.

Final profile ELF SHA-256 `d33a997f39e61c152d282f3b284fb57808fa99668ab6cd631c5470752f9e27e2`. Final Phantasm ELF SHA-256 `d974b8b906248da47c13c5d84b47819540d3440114143fe6b32240bfc56d67ad`.

Profile image size (bytes) · `FLASH: code:88488, data:149620, headers:8676 free:1784832 / RAM1: variables:313984, code:23976, padding:8792 free:177536 / RAM2: variables:520064 free:4224`.

Shipping Phantasm image size (bytes) · `FLASH: code:1346496, data:449736, headers:9056 free:226328 / RAM1: variables:313760, code:176120, padding:20488 free:13920 / RAM2: variables:520064 free:4224`.

**Exactness cross-check.** In frames 865–880, the root counter measured 413,592,198 cycles. At 600 MHz this gives 689,320.33 µs against the wall sum of 689,320 µs (+0.48 ppm). The capture passed `tools/parse_profile.py validate`.

## Frame cadence

**Live peak 43.708 ms** at frame 879. **0/949 live frames spilled**. At 480 RPM the half-turn deadline is 62.5 ms, leaving 18.792 ms at the peak. All live phases fit 16 fps. The driver covers one 10,368-pixel quadrant. The buffer wait is synchronization idle and is excluded from render.

Setup frame 1 took 1.429 ms render and 1.429 ms wall. The live mean was 24.848 ms. The highest mean across complete live windows was 43.082 ms.

The shipping ELF assigns 480 revolutions (60 s). The 61 complete raw dumps cover 61.415990 s, including 1.415990 s beyond the slot. The elapsed clock starts at effect construction. Each ISR snapshot interval includes the preceding dump overhead. In the dump crossing the deadline, subtracting subsequent draws from its end gives an upper bound on each completion time. Summing draws forward from the previous snapshot gives a lower bound. Both bounds allow 1 µs per draw for clock rounding. The single-effect harness does not record a live playlist handoff.

Frames 2–950 are confirmed live. Frames 951–957 have uncertain membership (43.399 ms peak, zero spills). Frames 958–976 fall after the cutoff. The ranked count excludes all uncertain frames and later padding. Including those frames would leave the peak and spill count unchanged. Counter analysis uses the first 59 complete dumps through frame 944. The final 8 undumped rows are outside the slot.

README cells: peak 🟢 43.708, spilled 🟢 0/949 (0.00%).

README setup frame 1: 1.429 ms.

The December 13 report recorded a live peak of 43.783 ms and setup of 1.475 ms. This capture changed those values by -0.075 ms and -0.046 ms respectively. The comparison spans source revisions and can include board variation.

## Phase-by-phase readout

Six spiral galaxies occupy the vertices of an octahedron. Particle motion and drawing continue throughout the 60-second slot. The trees follow the logged nesting. Columns give time per draw, cycles per draw (k = thousand, M = million), share of the root, calls per draw and time per call. Parent counters include their children.

### Entry and setup (frames 1–16)

```text
frame                          1.559ms 935.7k 100.0%
  pov_preserve_half           140.35µs  84.2k   9.0% ×0.94 150µs
  gx_draw_particles           794.83µs 476.9k  51.0% ×1 795µs
  gx_particle_step            404.65µs 242.8k  25.9% ×1 405µs
  gx_timeline_step             90.84µs  54.5k   5.8% ×1 90.8µs
  canvas_clear                101.71µs  61.0k   6.5% ×1 102µs
  canvas_buffer_wait            1.31µs    785   0.1% ×1 1.31µs
```

Wall min/mean/max was 1.162 / 1.559 / 1.934 ms. Render averaged 1.558 ms, with 0.405 ms in `gx_particle_step`. Only the first draw is setup. The other draws in this dump count toward the live result.

### Live peak (frames 865–880)

```text
frame                         43.083ms 25.85M 100.0%
  pov_preserve_half           145.00µs  87.0k   0.3% ×1 145µs
  gx_draw_particles           15.728ms  9.44M  36.5% ×1 1.57e+04µs
  gx_particle_step            26.995ms 16.20M  62.7% ×1 2.7e+04µs
  gx_timeline_step             92.17µs  55.3k   0.2% ×1 92.2µs
  canvas_clear                 95.15µs  57.1k   0.2% ×1 95.2µs
  canvas_buffer_wait            1.31µs    787   0.0% ×1 1.31µs
```

Wall min/mean/max was 42.591 / 43.083 / 43.709 ms. Render averaged 43.082 ms, with 26.995 ms in `gx_particle_step`. The peak draw ran 0.626 ms above this window’s mean. The particle step takes more time than drawing the stars and their cores.

### Last complete window (frames 929–944)

```text
frame                         41.784ms 25.07M 100.0%
  pov_preserve_half           144.18µs  86.5k   0.3% ×1 144µs
  gx_draw_particles           14.492ms  8.70M  34.7% ×1 1.45e+04µs
  gx_particle_step            26.936ms 16.16M  64.5% ×1 2.69e+04µs
  gx_timeline_step             89.30µs  53.6k   0.2% ×1 89.3µs
  canvas_clear                 95.59µs  57.4k   0.2% ×1 95.6µs
  canvas_buffer_wait            1.39µs    832   0.0% ×1 1.39µs
```

Wall min/mean/max was 41.047 / 41.784 / 42.757 ms. Render averaged 41.783 ms, with 26.936 ms in `gx_particle_step`. This mean is 1.299 ms below the mean in the peak frame’s dump.

### Per-pixel figures

The peak frame’s window (865–880) averaged 910.2 cycles in `gx_draw_particles` per quadrant pixel. This normalizes by image area. No `filter_blend` count was emitted, so blended pixels per frame, cycles per blend and scan cycles per blended pixel are unavailable.

## Column-ISR / DMA marshaling cost

The 59 complete dumps cover 59.415476 s on the ISR clock. Rates and CPU shares use that interval. Means use the logged total microseconds and call counts.

```text
Counter             Calls/s   Min/mean/max µs          CPU
isr_wake            18433.2   0.465/1.556/28.572       2.87%
  isr_pack           2284.7   4.535/5.818/9.377        1.33%
  isr_dma_submit     2284.7   0.578/0.938/10.432       0.21%
```

The inclusive flywheel interrupt uses 2.87% of the CPU. Packing (1.33%) and DMA submission (0.21%) run inside it. Submission starts an asynchronous transfer with a 230 µs wire budget for a 600-byte strobed column at 24 MHz. DMA completion and other interrupts have no separate counters.

At that average wake share, about 60.71 ms remains for other work per display interval. The measured render times already include interrupts. Every live phase meets 62.5 ms without a speedup.

## Summary ranking

The largest inclusive costs in the peak frame’s window (865–880) are listed below. Nested rows overlap.

1. `gx_particle_step` took 26.995 ms per frame (62.66%).
2. `gx_draw_particles` took 15.728 ms per frame (36.51%).
3. `pov_preserve_half` took 0.145 ms per frame (0.34%).

## Caveats

- CYCCNT runs during interrupts, so foreground timings include ISR time.
- A blend counter can attach to its first active parent and disappear under an inactive branch. An absent count does not imply zero blends. No extra per-pixel probes were enabled.
- Particle drawing uses shared Plot kernels for stars and Scan coverage for the cores. The timeline and particle counters separate scheduling from the particle step.
- Timing follows the authored schedule with no dwell compression or forced order. All live transitions remain in the frame counts.

## Harness

`targets/Profile/Profile.ino` selects `HS_PROFILE_TARGET=Galaxies` and `HS_PROFILE_WINDOW=16`. `just profile Galaxies` starts a standard capture. Use the Setup command for the acquisition length and window used here.
