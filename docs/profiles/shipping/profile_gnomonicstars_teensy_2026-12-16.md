# GnomonicStars on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

Point-in-time snapshot of the 60-second Phantasm slot. Replaces `profile_gnomonicstars_teensy_2026-12-16.md`. The local raw capture is `build/prof/20261216-review/gnomonicstars_ship.log`.

## Setup

| Item | Configuration |
|:---|:---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), 600 MHz |
| Image | Shipping `profile` environment, `-Os` with selective `HS_O3`, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, synchronized segment 0 master, flywheel and DMA interrupts enabled |
| Effect | GnomonicStars at 288×144 in a single-entry playlist |
| Method | `HS_PROFILE` cycle counters, 32 frames per dump, 64 s acquisition request |
| Reproduce | `HS_PROFILE_TREE=<checkout> HS_TEENSY_PORT=COM3 bash tools/profile_one.sh GnomonicStars profile 64 32` |

Raw log mtime 2026-12-16 07:46, America/Los_Angeles. The capture used a clean checkout of `14208d2277cdf730914f3ea92aff296073d60e3c` with `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `7e7aec16f2116812ed3bd9f2eddbc543f7d32d695767fbc2a2a9b199f957e6c8`.

The earlier capture and the final build produced byte-identical flash images for this effect. For reproduction, use the landed source. The measured Intel HEX matches `dee4430d0f19315ede63deb023070c2cc75fcfb1` at SHA-256 `485a802b3d3d5630afd937562f2d759271d2f453ed7f65edc935bd022c751abc`.

Capture profile ELF SHA-256 `0959062543149e54c750c0fbf6fe6d35320f7d3407afe9c44fcde1485806be18`. Capture Phantasm ELF SHA-256 `d0830cff57dbea730b2dad25d5a8421d480d66a9c21664481816dc41ebaf07c1`.

Final profile ELF SHA-256 `6c829ac0e5451483ef1eb4da7ef104ef6dd40812f8236f47e2646dca2a54a29e`. Final Phantasm ELF SHA-256 `d974b8b906248da47c13c5d84b47819540d3440114143fe6b32240bfc56d67ad`.

Profile image size (bytes) · `FLASH: code:72808, data:149188, headers:8404 free:1801216 / RAM1: variables:314080, code:20680, padding:12088 free:177440 / RAM2: variables:520064 free:4224`.

Shipping Phantasm image size (bytes) · `FLASH: code:1346496, data:449736, headers:9056 free:226328 / RAM1: variables:313760, code:176120, padding:20488 free:13920 / RAM2: variables:520064 free:4224`.

**Exactness cross-check.** In frames 193–224, the root counter measured 356,125,503 cycles. At 600 MHz this gives 593,542.51 µs against the wall sum of 593,542 µs (+0.85 ppm). The capture passed `tools/parse_profile.py validate`.

## Frame cadence

**Live peak 28.145 ms** at frame 787. **0/929 live frames spilled**. At 480 RPM the half-turn deadline is 62.5 ms, leaving 34.355 ms at the peak. All live phases fit 16 fps. The driver covers one 10,368-pixel quadrant. The buffer wait is synchronization idle and is excluded from render.

Setup frame 1 took 15.389 ms render and 15.389 ms wall. The live mean was 12.184 ms. The highest mean across complete live windows was 18.548 ms.

The shipping ELF assigns 480 revolutions (60 s). The 31 complete raw dumps cover 62.384232 s, including 2.384232 s beyond the slot. The elapsed clock starts at effect construction. Each ISR snapshot interval includes the preceding dump overhead. In the dump crossing the deadline, subtracting subsequent draws from its end gives an upper bound on each completion time. Summing draws forward from the previous snapshot gives a lower bound. Both bounds allow 1 µs per draw for clock rounding. The single-effect harness does not record a live playlist handoff.

Frames 2–930 are confirmed live. Frames 931–960 have uncertain membership (23.283 ms peak, zero spills). Frames 961–992 fall after the cutoff. The ranked count excludes all uncertain frames and later padding. Including those frames would leave the peak and spill count unchanged. Counter analysis uses the first 29 complete dumps through frame 928. The final 9 undumped rows are outside the slot.

README cells: peak 🟢 28.145, spilled 🟢 0/929 (0.00%).

README setup frame 1: 15.389 ms.

The December 13 report recorded a live peak of 28.291 ms and setup of 15.383 ms. This capture changed those values by -0.146 ms and +0.006 ms respectively. The comparison spans source revisions and can include board variation.

## Phase-by-phase readout

The effect scatters stars along a Fibonacci spiral. The changing projection varies the scan cost through the 60-second slot. The trees follow the logged nesting. Columns give time per draw, cycles per draw (k = thousand, M = million), share of the root, calls per draw and time per call. Parent counters include their children.

### Entry and setup (frames 1–32)

```text
frame                         10.656ms  6.39M 100.0%
  pov_preserve_half           138.89µs  83.3k   1.3% ×0.97 143µs
  gn_draw_stars               10.335ms  6.20M  97.0%
    gn_star_scan               8.651ms  5.19M  81.2% ×252.81 34.2µs
  gn_spiral_build              17.49µs  10.5k   0.2% ×0.03 560µs
  gn_timeline_step             62.27µs  37.4k   0.6%
    animation_mobius_step      21.58µs  12.9k   0.2% ×1 21.6µs
  canvas_clear                 90.63µs  54.4k   0.9% ×1 90.6µs
  canvas_buffer_wait            0.15µs     91   0.0% ×1 0.151µs
```

Wall min/mean/max was 4.555 / 10.656 / 15.389 ms. Render averaged 10.656 ms, with 10.335 ms in `gn_draw_stars`. Only the first draw is setup. The other draws in this dump count toward the live result.

### Live peak (frames 769–800)

```text
frame                         15.037ms  9.02M 100.0%
  pov_preserve_half           141.15µs  84.7k   0.9% ×1 141µs
  gn_draw_stars               14.740ms  8.84M  98.0%
    gn_star_scan              13.121ms  7.87M  87.3% ×241.78 54.3µs
  gn_timeline_step             61.14µs  36.7k   0.4%
    animation_mobius_step      21.12µs  12.7k   0.1% ×1 21.1µs
  canvas_clear                 86.43µs  51.9k   0.6% ×1 86.4µs
  canvas_buffer_wait            0.18µs    108   0.0% ×1 0.181µs
```

Wall min/mean/max was 5.755 / 15.037 / 28.145 ms. Render averaged 15.037 ms, with 14.740 ms in `gn_draw_stars`. The peak draw ran 13.108 ms above this window’s mean. The star scan runs inside the draw counter. Adding them would count the scan twice.

### Highest mean render (frames 193–224)

```text
frame                         18.548ms 11.13M 100.0%
  pov_preserve_half           141.95µs  85.2k   0.8% ×1 142µs
  gn_draw_stars               18.253ms 10.95M  98.4%
    gn_star_scan              16.675ms 10.00M  89.9% ×238.41 69.9µs
  gn_timeline_step             57.03µs  34.2k   0.3%
    animation_mobius_step      19.66µs  11.8k   0.1% ×1 19.7µs
  canvas_clear                 86.28µs  51.8k   0.5% ×1 86.3µs
  canvas_buffer_wait            0.18µs    108   0.0% ×1 0.181µs
```

Wall min/mean/max was 9.129 / 18.548 / 26.121 ms. Render averaged 18.548 ms, with 18.253 ms in `gn_draw_stars`. This mean exceeds that of the peak frame’s dump by 3.511 ms.

### Last complete window (frames 897–928)

```text
frame                         12.798ms  7.68M 100.0%
  pov_preserve_half           143.91µs  86.3k   1.1% ×1 144µs
  gn_draw_stars               12.501ms  7.50M  97.7%
    gn_star_scan              10.869ms  6.52M  84.9% ×233.34 46.6µs
  gn_timeline_step             57.15µs  34.3k   0.4%
    animation_mobius_step      19.50µs  11.7k   0.2% ×1 19.5µs
  canvas_clear                 86.10µs  51.7k   0.7% ×1 86.1µs
  canvas_buffer_wait            0.15µs     90   0.0% ×1 0.15µs
```

Wall min/mean/max was 7.836 / 12.798 / 17.300 ms. Render averaged 12.798 ms, with 12.501 ms in `gn_draw_stars`. This mean is 2.239 ms below the mean in the peak frame’s dump.

### Per-pixel figures

The peak frame’s window (769–800) averaged 759.3 cycles in `gn_star_scan` per quadrant pixel. This normalizes by image area. No `filter_blend` count was emitted, so blended pixels per frame, cycles per blend and scan cycles per blended pixel are unavailable.

## Column-ISR / DMA marshaling cost

The 29 complete dumps cover 58.390506 s on the ISR clock. Rates and CPU shares use that interval. Means use the logged total microseconds and call counts.

```text
Counter             Calls/s   Min/mean/max µs          CPU
isr_wake            18433.2   0.472/1.477/24.745       2.72%
  isr_pack           2284.3   4.535/5.568/9.743        1.27%
  isr_dma_submit     2284.3   0.578/0.936/4.087        0.21%
```

The inclusive flywheel interrupt uses 2.72% of the CPU. Packing (1.27%) and DMA submission (0.21%) run inside it. Submission starts an asynchronous transfer with a 230 µs wire budget for a 600-byte strobed column at 24 MHz. DMA completion and other interrupts have no separate counters.

At that average wake share, about 60.80 ms remains for other work per display interval. The measured render times already include interrupts. Every live phase meets 62.5 ms without a speedup.

## Summary ranking

The largest inclusive costs in the peak frame’s window (769–800) are listed below. Nested rows overlap.

1. `gn_draw_stars` took 14.740 ms per frame (98.02%).
2. `gn_star_scan` took 13.121 ms per frame (87.26%).
3. `pov_preserve_half` took 0.141 ms per frame (0.94%).

## Caveats

- CYCCNT runs during interrupts, so foreground timings include ISR time.
- A blend counter can attach to its first active parent and disappear under an inactive branch. An absent count does not imply zero blends. No extra per-pixel probes were enabled.
- The star scanner uses the optimized draw callback. Spiral setup has its own counter.
- Timing follows the authored schedule with no dwell compression or forced order. All live transitions remain in the frame counts.

## Harness

`targets/Profile/Profile.ino` selects `HS_PROFILE_TARGET=GnomonicStars` and `HS_PROFILE_WINDOW=32`. `just profile GnomonicStars` starts a standard capture. Use the Setup command for the acquisition length and window used here.
