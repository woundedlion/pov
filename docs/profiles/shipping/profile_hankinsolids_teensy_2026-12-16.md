# HankinSolids on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

Point-in-time snapshot of the 170-second Phantasm slot. Replaces `profile_hankinsolids_teensy_2026-12-16.md`. The local raw capture is `build/prof/20261216-review/hankinsolids_ship.log`.

## Setup

| Item | Configuration |
|:---|:---|
| Hardware | Teensy 4.0 on COM4 (serial 6362390), 600 MHz |
| Image | Shipping `profile` environment, `-Os` with selective `HS_O3`, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, synchronized segment 0 master, flywheel and DMA interrupts enabled |
| Effect | HankinSolids at 288×144 in a single-entry playlist |
| Method | `HS_PROFILE` cycle counters, 16 frames per dump, 173 s acquisition request |
| Reproduce | `HS_PROFILE_TREE=<checkout> HS_TEENSY_PORT=COM4 bash tools/profile_one.sh HankinSolids profile 173 16` |

Raw log mtime 2026-12-16 06:10, America/Los_Angeles. The capture used a clean checkout of `fc5f940bf563cecc35bc40abfd93eec7db8484ef` with `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `fd09a6f04d6d61899f00835586536c39df09eab39c2a5313ab653b4702323a2b`.

The earlier capture and the final build produced byte-identical flash images for this effect. For reproduction, use the landed source. The measured Intel HEX matches `dee4430d0f19315ede63deb023070c2cc75fcfb1` at SHA-256 `ce1c611bfda5c7093bc954e86e0f86f230b12765422ebecfd623ecc573b9ce81`.

Capture profile ELF SHA-256 `4b156f1100d23efbe0c7adfa610b8b57f316a1a896960090e59b0efcb99ceef0`. Capture Phantasm ELF SHA-256 `ba9fe8d6681533f4744a7df47164a627430e213cb1851a7b633ab2bb27bf4d56`.

Final profile ELF SHA-256 `da47b2ab3a91fa10341771cdfee099c2e93fc794bdf2d31254f989cfb7aa8457`. Final Phantasm ELF SHA-256 `d974b8b906248da47c13c5d84b47819540d3440114143fe6b32240bfc56d67ad`.

Profile image size (bytes) · `FLASH: code:170088, data:163592, headers:8336 free:1689600 / RAM1: variables:314656, code:33304, padding:32232 free:144096 / RAM2: variables:520064 free:4224`.

Shipping Phantasm image size (bytes) · `FLASH: code:1346496, data:449736, headers:9056 free:226328 / RAM1: variables:313760, code:176120, padding:20488 free:13920 / RAM2: variables:520064 free:4224`.

**Exactness cross-check.** In frames 1409–1424, the root counter measured 270,425,668 cycles. At 600 MHz this gives 450,709.45 µs against the wall sum of 450,710 µs (-1.23 ppm). The capture passed `tools/parse_profile.py validate`.

## Frame cadence

**Live peak 32.282 ms** at frame 1915 in truncatedDodecahedron. **0/2,703 live frames spilled**. At 480 RPM the half-turn deadline is 62.5 ms, leaving 30.218 ms at the peak. All live phases fit 16 fps. The driver covers one 10,368-pixel quadrant. The buffer wait is synchronization idle and is excluded from render.

Setup frame 1 took 19.801 ms render and 19.803 ms wall. The live mean was 17.341 ms. The highest mean across complete live windows was 28.168 ms.

The shipping ELF assigns 1,360 revolutions (170 s). The 171 complete raw dumps cover 171.388623 s, including 1.388623 s beyond the slot. The elapsed clock starts at effect construction. Each ISR snapshot interval includes the preceding dump overhead. In the dump crossing the deadline, subtracting subsequent draws from its end gives an upper bound on each completion time. Summing draws forward from the previous snapshot gives a lower bound. Both bounds allow 1 µs per draw for clock rounding. The single-effect harness does not record a live playlist handoff.

Frames 2–2704 are confirmed live. Frames 2705–2720 have uncertain membership (18.268 ms peak, zero spills). Frames 2721–2736 fall after the cutoff. The ranked count excludes all uncertain frames and later padding. Including those frames would leave the peak and spill count unchanged. Counter analysis uses the first 169 complete dumps through frame 2704. The final 9 undumped rows are outside the slot.

README cells: peak 🟢 32.282 (18), spilled 🟢 0/2703 (0.00%).

README setup frame 1: 19.801 ms.

The December 13 report recorded a live peak of 32.482 ms and setup of 19.899 ms. This capture changed those values by -0.200 ms and -0.098 ms respectively. The comparison spans source revisions and can include board variation.

## Phase-by-phase readout

The solid changes along a sequence of Conway operations. The angle sweeps on a fixed solid alternate with morphs, and several solids recur. The trees follow the logged nesting. Columns give time per draw, cycles per draw (k = thousand, M = million), share of the root, calls per draw and time per call. Parent counters include their children.

### Entry and setup (frames 1–16)

```text
frame                         17.124ms 10.27M 100.0%
  pov_preserve_half           134.04µs  80.4k   0.8% ×0.94 143µs
  hk_timeline_step            16.857ms 10.11M  98.4%
    hk_update_hankin           36.51µs  21.9k   0.2% ×0.94 38.9µs
    hk_draw_mesh              16.615ms  9.97M  97.0%
      hk_mesh_scan            16.231ms  9.74M  94.8%
        scan_face_sweep        8.665ms  5.20M  50.6%
          scan_sweep_column    2.560ms  1.54M  14.9% ×594 4.31µs
        mesh_sweep_paths       41.25µs  24.8k   0.2% ×4.12 10µs
        scan_face_setup       179.05µs 107.4k   1.0% ×4 44.8µs
        mesh_copy_capture      62.16µs  37.3k   0.4% ×4 15.5µs
        mesh_capture            5.94µs   3.6k   0.0% ×1.88 3.17µs
        mesh_classify          96.11µs  57.7k   0.6% ×0.81 118µs
        scan_mesh_raster       6.591ms  3.95M  38.5% ×6 1.1e+03µs
        scan_face_setup        78.71µs  47.2k   0.5% ×2.25 35µs
      hk_mesh_transform       194.81µs 116.9k   1.1% ×1 195µs
    hk_update_hankin           74.98µs  45.0k   0.4% ×1 75µs
  canvas_clear                103.06µs  61.8k   0.6% ×1 103µs
  canvas_buffer_wait            1.84µs   1.1k   0.0% ×1 1.84µs
```

Wall min/mean/max was 15.364 / 17.124 / 19.803 ms. Render averaged 17.122 ms, with 16.857 ms in `hk_timeline_step`. Only the first draw is setup. The other draws in this dump count toward the live result.

### Live peak in truncatedDodecahedron (frames 1905–1920)

```text
frame                         27.379ms 16.43M 100.0%
  pov_preserve_half           145.32µs  87.2k   0.5% ×1 145µs
  hk_timeline_step            27.107ms 16.26M  99.0%
    hk_update_hankin          345.49µs 207.3k   1.3% ×1 345µs
    hk_draw_mesh              26.229ms 15.74M  95.8%
      hk_mesh_scan            25.459ms 15.28M  93.0%
        scan_face_sweep        4.435ms  2.66M  16.2%
          scan_sweep_column    1.454ms 872.6k   5.3% ×209 6.96µs
        mesh_sweep_paths       23.08µs  13.8k   0.1% ×1.81 12.7µs
        scan_face_setup       172.98µs 103.8k   0.6% ×5.75 30.1µs
        mesh_copy_capture      97.73µs  58.6k   0.4% ×7.38 13.3µs
        mesh_capture          152.43µs  91.5k   0.6% ×3.62 42.1µs
        mesh_classify         219.79µs 131.9k   0.8% ×0.88 251µs
        scan_mesh_raster      18.401ms 11.04M  67.2% ×56.12 328µs
        scan_face_setup       961.00µs 576.6k   3.5% ×56.06 17.1µs
      hk_mesh_transform       529.19µs 317.5k   1.9% ×1 529µs
    hk_update_hankin          400.88µs 240.5k   1.5% ×1 401µs
  canvas_clear                 95.13µs  57.1k   0.3% ×1 95.1µs
  canvas_buffer_wait            1.62µs    973   0.0% ×1 1.62µs
```

Wall min/mean/max was 16.967 / 27.379 / 32.284 ms. Render averaged 27.378 ms, with 27.107 ms in `hk_timeline_step`. The peak draw ran 4.904 ms above this window’s mean. The peak occurs during the angle sweep. A different solid has the most expensive sustained window.

### Conway morph (frames 2513–2528)

```text
frame                         21.105ms 12.66M 100.0%
  pov_preserve_half           143.62µs  86.2k   0.7% ×1 144µs
  hk_timeline_step            20.841ms 12.50M  98.7%
    hk_conway_previous         36.42µs  21.9k   0.2% ×0.31 117µs
    hk_draw_mesh               3.530ms  2.12M  16.7%
      hk_mesh_scan             3.470ms  2.08M  16.4% ×0.31 1.11e+04µs
      hk_mesh_transform         3.33µs   2.0k   0.0% ×0.31 10.6µs
    hk_conway_compile          20.65µs  12.4k   0.1% ×0.31 66.1µs
    hk_conway_sweep            53.17µs  31.9k   0.3% ×0.31 170µs
    hk_update_hankin          322.93µs 193.8k   1.5% ×0.62 517µs
    hk_draw_mesh              16.008ms  9.61M  75.8%
      hk_mesh_scan            15.814ms  9.49M  74.9%
        scan_mesh_raster      17.957ms 10.77M  85.1% ×53.5 336µs
        scan_face_setup       825.25µs 495.2k   3.9% ×57.25 14.4µs
      hk_mesh_transform        21.25µs  12.7k   0.1% ×0.69 30.9µs
    hk_update_hankin          379.66µs 227.8k   1.8% ×0.69 552µs
  canvas_clear                 91.44µs  54.9k   0.4% ×1 91.4µs
  canvas_buffer_wait            1.36µs    816   0.0% ×1 1.36µs
```

Wall min/mean/max was 11.921 / 21.105 / 29.268 ms. Render averaged 21.104 ms, with 20.841 ms in `hk_timeline_step`. This dump spans an ownership change and contributes to the live result only.

### Most expensive qualifying window for truncatedCuboctahedron (frames 1409–1424)

```text
frame                         28.169ms 16.90M 100.0%
  pov_preserve_half           142.83µs  85.7k   0.5% ×1 143µs
  hk_timeline_step            27.902ms 16.74M  99.0%
    hk_update_hankin          278.81µs 167.3k   1.0% ×1 279µs
    hk_draw_mesh              27.163ms 16.30M  96.4%
      hk_mesh_scan            26.557ms 15.93M  94.3%
        scan_face_sweep        2.253ms  1.35M   8.0%
          scan_sweep_column   707.25µs 424.3k   2.5% ×72 9.82µs
        mesh_sweep_paths        8.04µs   4.8k   0.0% ×0.5 16.1µs
        scan_face_setup        58.35µs  35.0k   0.2% ×1.88 31.1µs
        mesh_copy_capture      22.22µs  13.3k   0.1% ×1.88 11.8µs
        mesh_capture          109.45µs  65.7k   0.4% ×3.75 29.2µs
        mesh_classify         151.50µs  90.9k   0.5% ×0.75 202µs
        scan_mesh_raster      22.399ms 13.44M  79.5% ×44.75 501µs
        scan_face_setup       804.67µs 482.8k   2.9% ×46.38 17.4µs
      hk_mesh_transform       380.20µs 228.1k   1.3% ×1 380µs
    hk_update_hankin          336.22µs 201.7k   1.2% ×1 336µs
  canvas_clear                 96.34µs  57.8k   0.3% ×1 96.3µs
  canvas_buffer_wait            1.60µs    963   0.0% ×1 1.6µs
```

Wall min/mean/max was 21.587 / 28.169 / 30.673 ms. Render averaged 28.168 ms, with 27.902 ms in `hk_timeline_step`. This mean exceeds that of the peak frame’s dump by 0.790 ms.

### Per-preset table

The angle sweep must record one call per frame at each Hankin update site. The selection excludes Conway operations and both ends of each contiguous visit. All visits to a solid contribute to its live count. Loading markers name the solid without mesh counts. Each row uses the most expensive complete, single-owner window by `hk_timeline_step`. Scope and render are window means per frame. Peaks, cadence and spill counts include all confirmed live frames under the serial marker, including transitions. The 18 owner peaks range from 18.130 to 32.282 ms.

| Owner | Windows | Frames | Blends/f | `hk_timeline_step` ms | Render ms | Peak ms | Peak frame | fps | Spilled |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| truncatedCuboctahedron | 4 | 1409–1424 | — | 27.902 | 28.168 | 30.671 | 1420 | 16 | 0/117 |
| truncatedCube | 5 | 961–976 | — | 27.337 | 27.608 | 31.329 | 972 | 16 | 0/105 |
| truncatedDodecahedron | 4 | 1905–1920 | — | 27.107 | 27.378 | 32.282 | 1915 | 16 | 0/105 |
| truncatedIcosidodecahedron | 4 | 2369–2384 | — | 27.101 | 27.366 | 31.196 | 2379 | 16 | 0/117 |
| snubDodecahedron | 4 | 2545–2560 | — | 26.452 | 26.718 | 30.042 | 2597 | 16 | 0/117 |
| rhombicosidodecahedron | 4 | 2193–2208 | — | 25.652 | 25.924 | 28.593 | 2199 | 16 | 0/117 |
| truncatedIcosahedron | 4 | 2033–2048 | — | 25.565 | 25.826 | 27.883 | 2035 | 16 | 0/105 |
| snubCube | 5 | 1553–1568 | — | 23.421 | 23.686 | 28.984 | 1628 | 16 | 0/117 |
| truncatedOctahedron | 4 | 1089–1104 | — | 23.250 | 23.518 | 25.269 | 1100 | 16 | 0/105 |
| icosidodecahedron | 4 | 1793–1808 | — | 22.147 | 22.418 | 25.988 | 1809 | 16 | 0/285 |
| truncatedTetrahedron | 4 | 737–752 | — | 22.065 | 22.339 | 27.249 | 732 | 16 | 0/105 |
| rhombicuboctahedron | 4 | 1249–1264 | — | 20.013 | 20.281 | 23.063 | 1216 | 16 | 0/105 |
| dodecahedron | 4 | 465–480 | — | 19.764 | 20.032 | 22.670 | 480 | 16 | 0/225 |
| octahedron | 4 | 289–304 | — | 18.999 | 19.269 | 21.485 | 289 | 16 | 0/177 |
| icosahedron | 4 | 625–640 | — | 18.533 | 18.805 | 22.791 | 569 | 16 | 0/176 |
| cuboctahedron | 4 | 849–864 | — | 18.506 | 18.774 | 21.096 | 828 | 16 | 0/285 |
| cube | 4 | 193–208 | — | 18.328 | 18.599 | 22.395 | 190 | 16 | 0/213 |
| tetrahedron | 4 | 17–32 | — | 15.572 | 15.843 | 18.130 | 4 | 16 | 0/127 |

### Per-pixel figures

The peak frame’s window (1905–1920) averaged 1473.3 cycles in `hk_mesh_scan` per quadrant pixel. This normalizes by image area. No `filter_blend` count was emitted, so blended pixels per frame, cycles per blend and scan cycles per blended pixel are unavailable.

Repeated labels identify separate call sites. A counter used by multiple parents can appear outside the frame tree. Its cycles are already included in the frame time.

## Column-ISR / DMA marshaling cost

The 169 complete dumps cover 169.386640 s on the ISR clock. Rates and CPU shares use that interval. Means use the logged total microseconds and call counts.

```text
Counter             Calls/s   Min/mean/max µs          CPU
isr_wake            18433.2   0.455/1.723/30.052       3.18%
  isr_pack           2297.2   6.293/7.496/20.520       1.72%
  isr_dma_submit     2297.2   0.575/0.933/11.575       0.21%
```

The inclusive flywheel interrupt uses 3.18% of the CPU. Packing (1.72%) and DMA submission (0.21%) run inside it. Submission starts an asynchronous transfer with a 230 µs wire budget for a 600-byte strobed column at 24 MHz. DMA completion and other interrupts have no separate counters.

At that average wake share, about 60.51 ms remains for other work per display interval. The measured render times already include interrupts. Every live phase meets 62.5 ms without a speedup.

## Summary ranking

The largest inclusive costs in the peak frame’s window (1905–1920) are listed below. Nested rows overlap.

1. `hk_timeline_step` took 27.107 ms per frame (99.00%).
2. `hk_draw_mesh` took 26.229 ms per frame (95.80%).
3. `hk_mesh_scan` took 25.459 ms per frame (92.99%).

## Caveats

- CYCCNT runs during interrupts, so foreground timings include ISR time.
- A blend counter can attach to its first active parent and disappear under an inactive branch. An absent count does not imply zero blends. No extra per-pixel probes were enabled.
- The mesh scanner and capture helpers use selective optimization during angle sweeps and morphs.
- Timing follows the authored schedule with no dwell compression or forced order. All live transitions remain in the frame counts.

## Harness

`targets/Profile/Profile.ino` selects `HS_PROFILE_TARGET=HankinSolids` and `HS_PROFILE_WINDOW=16`. `just profile HankinSolids` starts a standard capture. Use the Setup command for the acquisition length and window used here.
