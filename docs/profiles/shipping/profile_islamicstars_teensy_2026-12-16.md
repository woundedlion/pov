# IslamicStars on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

Point-in-time snapshot of the 306-second Phantasm slot. Replaces `profile_islamicstars_teensy_2026-12-16.md`. The local raw capture is `build/prof/20261216-review/islamicstars_ship.log`.

## Setup

| Item | Configuration |
|:---|:---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), 600 MHz |
| Image | Shipping `profile` environment, `-Os` with selective `HS_O3`, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, synchronized segment 0 master, flywheel and DMA interrupts enabled |
| Effect | IslamicStars at 288×144 in a single-entry playlist |
| Method | `HS_PROFILE` cycle counters, 16 frames per dump, 309 s acquisition request |
| Reproduce | `HS_PROFILE_TREE=<checkout> HS_TEENSY_PORT=COM3 bash tools/profile_one.sh IslamicStars profile 309 16` |

Raw log mtime 2026-12-16 07:42, America/Los_Angeles. The capture used a clean checkout of `14208d2277cdf730914f3ea92aff296073d60e3c` with `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `7de57f26d267cac18513ff8efede99a5ef55a787101b0d5bc5f6756444091408`.

The earlier capture and the final build produced byte-identical flash images for this effect. For reproduction, use the landed source. The measured Intel HEX matches `dee4430d0f19315ede63deb023070c2cc75fcfb1` at SHA-256 `a266d35cdd56618b9a8b5efbdd253767567c3494ef5e33ff5fdd79802957859a`.

Capture profile ELF SHA-256 `9d4d6807966bd619e6b357775a1c0c9a3dc561398c0172dfe7ea3d6e734f6f9d`. Capture Phantasm ELF SHA-256 `d0830cff57dbea730b2dad25d5a8421d480d66a9c21664481816dc41ebaf07c1`.

Final profile ELF SHA-256 `34b5fcb1317aac5ac74beb11028d0635b5f3f56cb58963cf5c3ce3cf85a93c2a`. Final Phantasm ELF SHA-256 `d974b8b906248da47c13c5d84b47819540d3440114143fe6b32240bfc56d67ad`.

Profile image size (bytes) · `FLASH: code:196080, data:196528, headers:8800 free:1630208 / RAM1: variables:314688, code:32184, padding:584 free:176832 / RAM2: variables:520064 free:4224`.

Shipping Phantasm image size (bytes) · `FLASH: code:1346496, data:449736, headers:9056 free:226328 / RAM1: variables:313760, code:176120, padding:20488 free:13920 / RAM2: variables:520064 free:4224`.

**Exactness cross-check.** In frames 2049–2064, the root counter measured 534,220,730 cycles. At 600 MHz this gives 890,367.88 µs against the wall sum of 890,368 µs (-0.13 ppm). The capture passed `tools/parse_profile.py validate`.

## Frame cadence

**Live peak 57.753 ms** at frame 2055 in dodecahedron_hk35_ambo_hk62_ambo_relax_hk42. **0/4,879 live frames spilled**. At 480 RPM the half-turn deadline is 62.5 ms, leaving 4.747 ms at the peak. All live phases fit 16 fps. The driver covers one 10,368-pixel quadrant. The buffer wait is synchronization idle and is excluded from render.

Setup frame 1 took 17.325 ms render and 17.327 ms wall. The live mean was 24.602 ms. The highest mean across complete live windows was 55.647 ms.

The shipping ELF assigns 2,448 revolutions (306 s). The 307 complete raw dumps cover 307.385407 s, including 1.385407 s beyond the slot. The elapsed clock starts at effect construction. Each ISR snapshot interval includes the preceding dump overhead. In the dump crossing the deadline, subtracting subsequent draws from its end gives an upper bound on each completion time. Summing draws forward from the previous snapshot gives a lower bound. Both bounds allow 1 µs per draw for clock rounding. The single-effect harness does not record a live playlist handoff.

Frames 2–4880 are confirmed live. Frames 4881–4896 have uncertain membership (26.441 ms peak, zero spills). Frames 4897–4912 fall after the cutoff. The ranked count excludes all uncertain frames and later padding. Including those frames would leave the peak and spill count unchanged. Counter analysis uses the first 305 complete dumps through frame 4880. The final 9 undumped rows are outside the slot.

README cells: peak 🟢 57.753 (16), spilled 🟢 0/4879 (0.00%).

README setup frame 1: 17.325 ms.

The December 13 report recorded a live peak of 57.854 ms and setup of 17.269 ms. This capture changed those values by -0.101 ms and +0.056 ms respectively. The comparison spans source revisions and can include board variation.

## Phase-by-phase readout

The carousel visits 16 recipes. Each starts with a seed mesh, builds the next shape and animates its faces before the next fade. The trees follow the logged nesting. Columns give time per draw, cycles per draw (k = thousand, M = million), share of the root, calls per draw and time per call. Parent counters include their children.

### Entry and setup (frames 1–16)

```text
frame                         10.873ms  6.52M 100.0%
  pov_preserve_half           136.88µs  82.1k   1.3% ×0.94 146µs
  is_timeline_step            10.588ms  6.35M  97.4%
    is_draw_shape             10.383ms  6.23M  95.5%
      is_mesh_scan            10.130ms  6.08M  93.2%
        scan_mesh_raster       9.721ms  5.83M  89.4% ×7.94 1.22e+03µs
        scan_face_setup       176.82µs 106.1k   1.6% ×7.94 22.3µs
      is_face_offsets           9.14µs   5.5k   0.1% ×1 9.14µs
      is_mesh_transform        18.28µs  11.0k   0.2% ×1 18.3µs
      mesh_visibility          58.27µs  35.0k   0.5% ×1 58.3µs
  is_ripple_prepare             3.93µs   2.4k   0.0% ×1 3.93µs
  canvas_clear                 94.64µs  56.8k   0.9% ×1 94.6µs
  canvas_buffer_wait            2.83µs   1.7k   0.0% ×1 2.83µs
```

Wall min/mean/max was 9.158 / 10.873 / 17.327 ms. Render averaged 10.870 ms, with 10.588 ms in `is_timeline_step`. Only the first draw is setup. The other draws in this dump count toward the live result.

### Live peak in dodecahedron_hk35_ambo_hk62_ambo_relax_hk42 (frames 2049–2064)

```text
scan_face_setup               484.74µs 290.8k   0.9% ×20.5 23.6µs
mesh_copy_capture             480.50µs 288.3k   0.9% ×25.19 19.1µs
mesh_capture                   3.057ms  1.83M   5.5% ×5 611µs
mesh_classify                  1.582ms 948.9k   2.8% ×1 1.58e+03µs
frame                         55.648ms 33.39M 100.0%
  pov_preserve_half           138.90µs  83.3k   0.2% ×1 139µs
  is_timeline_step            55.333ms 33.20M  99.4%
    is_draw_shape             55.157ms 33.09M  99.1%
      is_mesh_scan            46.253ms 27.75M  83.1%
        scan_face_sweep        5.608ms  3.36M  10.1%
          scan_sweep_column    2.355ms  1.41M   4.2% ×144 16.4µs
        mesh_sweep_paths      122.53µs  73.5k   0.2% ×1 123µs
        scan_mesh_raster      25.779ms 15.47M  46.3% ×389.56 66.2µs
        scan_face_setup        5.621ms  3.37M  10.1% ×428.56 13.1µs
      is_face_offsets          40.31µs  24.2k   0.1% ×1 40.3µs
      is_mesh_transform        2.475ms  1.49M   4.4% ×1 2.48e+03µs
      mesh_visibility          1.220ms 732.3k   2.2% ×1 1.22e+03µs
  is_ripple_prepare            14.86µs   8.9k   0.0% ×1 14.9µs
  canvas_clear                 99.16µs  59.5k   0.2% ×1 99.2µs
  canvas_buffer_wait            1.80µs   1.1k   0.0% ×1 1.8µs
```

Wall min/mean/max was 53.547 / 55.648 / 57.754 ms. Render averaged 55.647 ms, with 55.333 ms in `is_timeline_step`. The peak draw ran 2.106 ms above this window’s mean. The peak occurs after construction, with the completed mesh visible throughout the dump.

### Mesh construction (frames 2481–2496)

```text
scan_mesh_raster              33.826ms 20.30M  75.2% ×203.44 166µs
scan_face_setup                3.159ms  1.90M   7.0% ×219.69 14.4µs
mesh_visibility               533.75µs 320.3k   1.2% ×1 534µs
frame                         44.982ms 26.99M 100.0%
  pov_preserve_half           143.60µs  86.2k   0.3% ×1 144µs
  is_timeline_step            43.735ms 26.24M  97.2%
    hk_conway_previous         1.021ms 612.9k   2.3% ×0.94 1.09e+03µs
    is_build_draw             40.920ms 24.55M  91.0%
      is_build_scan           39.868ms 23.92M  88.6%
        scan_face_setup        51.70µs  31.0k   0.1% ×2.5 20.7µs
        mesh_copy_capture      48.42µs  29.1k   0.1% ×2.62 18.4µs
        mesh_capture          353.59µs 212.2k   0.8% ×2.81 126µs
        mesh_classify         346.23µs 207.7k   0.8% ×0.56 616µs
      is_mesh_transform        66.90µs  40.1k   0.1% ×1 66.9µs
    hk_conway_compile         402.43µs 241.5k   0.9% ×1 402µs
    hk_conway_sweep            1.164ms 698.3k   2.6% ×1 1.16e+03µs
  is_ripple_prepare             4.12µs   2.5k   0.0% ×1 4.12µs
  canvas_clear                 97.22µs  58.3k   0.2% ×1 97.2µs
  canvas_buffer_wait            1.74µs   1.0k   0.0% ×1 1.74µs
```

Wall min/mean/max was 41.113 / 44.982 / 55.593 ms. Render averaged 44.981 ms, with 43.735 ms in `is_timeline_step`. Construction accounts for 40.920 ms per frame here. This dump is excluded from completed-mesh timings.

### Transition from dodecahedron_hk35_ambo_hk62_ambo_relax_hk42 to octahedron_hk17_ambo_hk73 (frames 2145–2160)

```text
frame                         34.389ms 20.63M 100.0%
  pov_preserve_half           141.32µs  84.8k   0.4% ×1 141µs
  is_timeline_step            34.114ms 20.47M  99.2%
    is_draw_shape             33.883ms 20.33M  98.5%
      is_mesh_scan            31.176ms 18.71M  90.7%
        scan_mesh_raster      25.067ms 15.04M  72.9% ×347.94 72µs
        scan_face_setup        4.685ms  2.81M  13.6% ×366.75 12.8µs
      is_face_offsets         454.66µs 272.8k   1.3% ×1 455µs
      is_mesh_transform       170.81µs 102.5k   0.5% ×1 171µs
      mesh_visibility          1.173ms 704.1k   3.4% ×1 1.17e+03µs
  is_ripple_prepare             3.21µs   1.9k   0.0% ×1 3.21µs
  canvas_clear                 87.45µs  52.5k   0.3% ×1 87.5µs
  canvas_buffer_wait            1.52µs    914   0.0% ×1 1.52µs
```

Wall min/mean/max was 31.621 / 34.389 / 35.534 ms. Render averaged 34.388 ms, with 34.114 ms in `is_timeline_step`. This dump spans an ownership change and contributes to the live result only.

### Per-preset table

The peak of `truncatedIcosidodecahedron_truncate50d_ambo_dual` falls at frame 2481 during construction (55.592 ms). Its most expensive completed-mesh window averages 31.296 ms. Keeping the build in the live peak and out of the hold column exposes both costs.

A qualifying window starts after the built marker, clears the 16-frame fades with a one-frame guard, draws one shape per frame and records no build calls. V/E/F/I lists vertices, edges, faces and incidences from the seed and completion messages. Face culling makes raster call counts vary. Each row uses the most expensive complete, single-owner window by `is_timeline_step`. Scope and render are window means per frame. Peaks, cadence and spill counts include all confirmed live frames under the serial marker, including transitions. The 16 owner peaks range from 26.480 to 57.753 ms.

| Owner | Seed → built V/E/F/I | Windows | Frames | Blends/f | `is_timeline_step` ms | Render ms | Peak ms | Peak frame | fps | Spilled |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| dodecahedron_hk35_ambo_hk62_ambo_relax_hk42 | 20/30/12/60 → 3240/4320/1082/8640 | 9 | 2049–2064 | — | 55.333 | 55.647 | 57.753 | 2055 | 16 | 0/352 |
| truncatedIcosahedron_ambo_relax_truncate001_hankin59 | 60/90/32/180 → 1620/2160/542/4320 | 9 | 1425–1440 | — | 43.872 | 44.186 | 47.529 | 1432 | 16 | 0/288 |
| icosahedron_truncate25_hk60_ambo_relax100_hk60 | 12/30/20/60 → 1620/2160/542/4320 | 8 | 4785–4800 | — | 39.076 | 39.390 | 41.197 | 4781 | 16 | 0/305 |
| icosahedron_snub_relax_truncate033_hankin62 | 12/30/20/60 → 1350/1800/452/3600 | 9 | 4465–4480 | — | 32.822 | 33.134 | 34.749 | 4475 | 16 | 0/288 |
| truncatedCube_hk90_meta | 24/36/14/72 → 218/648/432/1296 | 9 | 1137–1152 | — | 32.605 | 32.915 | 50.260 | 934 | 16 | 0/368 |
| truncatedIcosidodecahedron_truncate50d_ambo_dual | 120/180/62/360 → 542/1080/540/2160 | 9 | 2641–2656 | — | 30.992 | 31.296 | 55.592 | 2481 | 16 | 0/312 |
| truncatedIcosahedron_hk58_chamfer63 | 60/90/32/180 → 990/1440/452/2880 | 9 | 417–432 | — | 30.866 | 31.180 | 32.820 | 408 | 16 | 0/248 |
| dodecahedron_hk72_ambo_dual_hk20 | 20/30/12/60 → 540/720/182/1440 | 9 | 4177–4192 | — | 30.737 | 31.054 | 34.147 | 4187 | 16 | 0/352 |
| rhombicuboctahedron_hk63_ambo_hk63 | 24/48/26/96 → 864/1152/290/2304 | 9 | 3553–3568 | — | 29.809 | 30.124 | 31.972 | 3553 | 16 | 0/280 |
| icosahedron_ambo_truncate033_hankin59 | 12/30/20/60 → 540/720/182/1440 | 9 | 1697–1712 | — | 27.927 | 28.243 | 30.177 | 1693 | 16 | 0/272 |
| snubDodecahedron_truncate5d_ambo_dual | 60/150/92/300 → 452/900/450/1800 | 9 | 3265–3280 | — | 26.256 | 26.564 | 35.692 | 3105 | 16 | 0/312 |
| dodecahedron_hk54_ambo_hk72 | 20/30/12/60 → 540/720/182/1440 | 9 | 3825–3840 | — | 26.005 | 26.319 | 27.358 | 3834 | 16 | 0/280 |
| dodecahedron_bevel2_relax_gyro | 20/30/12/60 → 542/900/360/1800 | 9 | 769–784 | — | 25.980 | 26.288 | 34.649 | 656 | 16 | 0/352 |
| dodecahedron_hk62_ambo_hk62 | 20/30/12/60 → 540/720/182/1440 | 9 | 177–192 | — | 25.226 | 25.539 | 26.480 | 187 | 16 | 0/278 |
| octahedron_hk17_ambo_hk73 | 6/12/8/24 → 216/288/74/576 | 9 | 2321–2336 | — | 25.185 | 25.502 | 34.849 | 2160 | 16 | 0/280 |
| icosidodecahedron_truncate5d_ambo_dual | 30/60/32/120 → 182/360/180/720 | 9 | 2929–2944 | — | 19.784 | 20.097 | 27.416 | 2752 | 16 | 0/312 |

### Per-pixel figures

The peak frame’s window (2049–2064) averaged 2676.7 cycles in `is_mesh_scan` per quadrant pixel. This normalizes by image area. No `filter_blend` count was emitted, so blended pixels per frame, cycles per blend and scan cycles per blended pixel are unavailable.

Repeated labels identify separate call sites. A counter used by multiple parents can appear outside the frame tree. Its cycles are already included in the frame time.

## Column-ISR / DMA marshaling cost

The 305 complete dumps cover 305.399172 s on the ISR clock. Rates and CPU shares use that interval. Means use the logged total microseconds and call counts.

```text
Counter             Calls/s   Min/mean/max µs          CPU
isr_wake            18433.2   0.373/1.745/28.097       3.22%
  isr_pack           2300.2   4.535/7.436/21.655       1.71%
  isr_dma_submit     2300.2   0.577/0.934/11.453       0.21%
```

The inclusive flywheel interrupt uses 3.22% of the CPU. Packing (1.71%) and DMA submission (0.21%) run inside it. Submission starts an asynchronous transfer with a 230 µs wire budget for a 600-byte strobed column at 24 MHz. DMA completion and other interrupts have no separate counters.

At that average wake share, about 60.49 ms remains for other work per display interval. The measured render times already include interrupts. Every live phase meets 62.5 ms without a speedup.

## Summary ranking

The largest inclusive costs in the peak frame’s window (2049–2064) are listed below. Nested rows overlap.

1. `is_timeline_step` took 55.333 ms per frame (99.43%).
2. `is_draw_shape` took 55.157 ms per frame (99.12%).
3. `is_mesh_scan` took 46.253 ms per frame (83.12%).

## Caveats

- CYCCNT runs during interrupts, so foreground timings include ISR time.
- A blend counter can attach to its first active parent and disappear under an inactive branch. An absent count does not imply zero blends. No extra per-pixel probes were enabled.
- The mesh scanner and mesh capture helpers use selective optimization. Visibility determines which faces enter the rasterizer.
- Timing follows the authored schedule with no dwell compression or forced order. All live transitions remain in the frame counts.

## Harness

`targets/Profile/Profile.ino` selects `HS_PROFILE_TARGET=IslamicStars` and `HS_PROFILE_WINDOW=16`. `just profile IslamicStars` starts a standard capture. Use the Setup command for the acquisition length and window used here.
