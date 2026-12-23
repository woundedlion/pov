# On-device effect profiles — Teensy 4.0, segmented mode

On-device timing for the **46 effects in the Phantasm image** included 75,941 live
draws on COM3 and COM4 at 480 RPM. AlienOcean had the highest live peak at 75.331 ms.
The boards recorded 424 spills and 0 reported DMA overruns. The image missed the
timing gate. AlienOcean, Knotwork and AshCloud reached or exceeded 60 ms. AlienOcean
accounted for 423 spills and Knotwork for one.

The [full-image report](phantasm-full-image-2026-12-22-ce8b6862a.md) and
[CSV](phantasm-full-image-2026-12-22-ce8b6862a.csv) compare the shipping image at
`ce8b6862a` with the [previous sweep](phantasm-full-image-2026-12-21-04b7975d6.md).
The [earlier Knotwork cycling trial](phantasm-knotwork-cycling-2026-12-18.md)
covers all four standalone segments with the reference flash placement.

Recorded capture revisions retain their original IDs. The
[source revision crosswalk](source_revisions.json) preserves each one-to-one
metadata rewrite in `current_commit`. For a published-branch source tree, use
`published_commit` when present, otherwise `current_commit`; these commits have
identical trees. Targets `013bf2db1b`, `449e8f9c5f` and `75bd9d5f4b`
resolve only from retained local branches. None has an identical-tree twin on
the published branch.

The standalone Profile harness captured ISR counters and their timestamp together
with interrupts masked. ISR CPU shares use the separately logged `ISR window`
interval between successive snapshots, including report output between them.
The frame header's elapsed window excludes the preceding report output.

The archive checker validates setup-frame values against each report's
`README setup frame 1` value and capture timestamps against retained capture
metadata. Six historical reports lack timestamp metadata:
[ShapeShifter O3](O3/profile_shapeshifter_teensy_2026-09-25.md),
[Raymarch O3](O3/profile_raymarch_teensy_2026-09-20.md),
[Octet 4D](shipping/profile_hyperlattice_octet4d_teensy_2026-09-28.md),
[Octet 3D](shipping/profile_hyperlattice_octet_preset3_teensy_2026-09-28.md),
[Octet wide](shipping/profile_hyperlattice_octet_preset5_teensy_2026-09-28.md),
and [MobiusRings](excluded/profile_mobiusrings_teensy_2026-10-13.md).
For these fixed historical report paths only, capture cells receive
calendar/time format checks. Their timestamp cells remain historical index
metadata rather than values verified against the report or raw capture.

## Capture configurations

The historical standalone profiling epoch defaulted to one hour. Images built before 2026-10-11
(`e70ec46de`) ignored `HS_PROFILE_EPOCH_REVS`, so older reports listing an
override ran on the default epoch.

Timing sets contain one canonical report per effect, with optional supplemental
reports identified by underscore-separated variant suffixes before `_teensy_`.
Each effect/variant pair has one dated report per set. Supplemental reports use
the same title, date, section, roster, and index checks as canonical reports;
they do not satisfy the required canonical shipping coverage. The linked
October 17 GridSpace comparison retains its original filename without a variant
suffix and is treated as the `temporal_comparison` supplement.

### Shipping full image

The current shipping columns come from one full Phantasm firmware image at
480 RPM. The two boards selected consecutive show slots at runtime in
standalone segment 0 mode.

### Historical selective-O3

The [`profile` report set](shipping/README.md#historical-standalone-profiles) used standalone builds with `-Os` and
landed `HS_O3` hot-loop regions active.

### Global-O3 reference

The [`profile_o3` report set](O3/README.md) replaces `-Os` with global `-O3`;
both images share the base `-ffast-math -fno-finite-math-only` flags. It is a
single-effect optimization ceiling, not a shippable full-roster image.

## Shipping/O3 captures

Rows rank by full-image shipping live peak, highest first. The signed delta in
each shipping peak cell is in milliseconds against the previous full-image
sweep at cbe3214fd (new minus old). Setup frame 1 measures construction and
the first draw. Spill counts cover live draws over the 62.5 ms display window.
🟢 marks zero spills and 🔴 marks any spill.

Effect links open the [shipping reports](shipping/README.md) for this full sweep.
Dominant scope links open the historical standalone diagnostics. O3 timings and
FLASH/ITCM deltas retain their original sources. See the
[standalone archive](shipping/README.md#historical-standalone-profiles) for preset buckets and
earlier device runs, including the [bidirectional Filigree capture](shipping/profile_filigree_bidirectional_teensy_2026-11-20.md).

| Effect | Dominant scope | Ship peak steady ms | Ship setup frame 1 ms | O3 peak ms | Ship spilled | O3 spilled | FLASH code Δ | ITCM Δ | Ship board | Ship show s | Captured |
|---|---|--:|--:|--:|--:|--:|--:|--:|---|--:|---|
| [AlienOcean](shipping/profile_alienocean_full_image_teensy_2026-12-22.md) / [O3](O3/profile_alienocean_teensy_2026-08-26.md) | [`fx_shader_draw`](shipping/profile_alienocean_teensy_2026-12-17.md) | 🔴 75.331 (Δ +43.479) | 140.185 | 🟢 24.98 | 🔴 423/423 (100.00%) | 🟢 0/1088 (0%) | +13,648 B | +11,440 B | COM4 | 30 | ship 2026-12-22<br>O3 2026-08-26 02:28 |
| [Knotwork](shipping/profile_knotwork_full_image_teensy_2026-12-22.md) | [`fx_shader_draw`](shipping/profile_knotwork_teensy_2026-12-17.md) | 🔴 63.199 (Δ +8.658) | 87.878 | — | 🔴 1/3166 (0.03%) | — | — | — | COM3 | 198 | ship 2026-12-22 |
| [AshCloud](shipping/profile_ashcloud_full_image_teensy_2026-12-22.md) / [O3](O3/profile_ashcloud_teensy_2026-08-26.md) | [`fx_shader_draw`](shipping/profile_ashcloud_teensy_2026-12-17.md) | 🟢 62.332 (Δ +4.469) | 95.805 | 🔴 79.81 | 🟢 0/966 (0.00%) | 🔴 544/544 (100%) | +16,608 B | +12,112 B | COM4 | 60 | ship 2026-12-22<br>O3 2026-08-26 02:45 |
| [AlienBrain](shipping/profile_alienbrain_full_image_teensy_2026-12-22.md) / [O3](O3/profile_alienbrain_teensy_2026-08-26.md) | [`fx_shader_draw`](shipping/profile_alienbrain_teensy_2026-12-17.md) | 🟢 59.750 (Δ +18.880) | 108.151 | 🟢 27.90 (5) | 🟢 0/3846 (0.00%) | 🟢 0/4768 (0%) | +14,560 B | +11,712 B | COM3 | 240 | ship 2026-12-22<br>O3 2026-08-26 02:24 |
| [HyperLattice](shipping/profile_hyperlattice_full_image_teensy_2026-12-22.md) / [O3](O3/profile_hyperlattice_architecture_teensy_2026-10-01.md) | [`hl_shader_draw`](shipping/profile_hyperlattice_teensy_2026-12-17.md) | 🟢 58.100 (Δ +1.303) | 49.857 | 🟢 36.975 (3) | 🟢 0/4806 (0.00%) | 🟢 0/2696 (0.00%) | +9,616 B | +4,912 B | COM4 | 300 | ship 2026-12-22<br>O3 2026-10-01 09:26 |
| [JewelMelt](shipping/profile_jewelmelt_full_image_teensy_2026-12-22.md) | [`fx_shader_draw`](shipping/profile_jewelmelt_teensy_2026-12-17.md) | 🟢 57.570 (Δ +2.293) | 93.052 | — | 🟢 0/966 (0.00%) | — | — | — | COM3 | 60 | ship 2026-12-22 |
| [Filigree](shipping/profile_filigree_full_image_teensy_2026-12-22.md) | [`fx_shader_draw`](shipping/profile_filigree_teensy_2026-12-17.md) | 🟢 57.529 (Δ +2.076) | 140.560 | — | 🟢 0/1254 (0.00%) | — | — | — | COM3 | 78 | ship 2026-12-22 |
| [Millefiori](shipping/profile_millefiori_full_image_teensy_2026-12-22.md) | [`fx_shader_draw`](shipping/profile_millefiori_teensy_2026-12-17.md) | 🟢 57.469 (Δ +2.407) | 92.813 | — | 🟢 0/966 (0.00%) | — | — | — | COM3 | 60 | ship 2026-12-22 |
| [ShapeShifter](shipping/profile_shapeshifter_full_image_teensy_2026-12-22.md) / [O3](O3/profile_shapeshifter_teensy_2026-09-25.md) | [`ss_draw_all`](shipping/profile_shapeshifter_teensy_2026-12-17.md) | 🟢 57.203 (Δ +0.300) | 85.802 | 🟢 60.05 (9) | 🟢 0/4310 (0.00%) | 🟢 0/2457 (0.00%) | +29,288 B | +24,496 B | COM3 | 269 | ship 2026-12-22<br>O3 2026-09-25 07:29 |
| [MeshFeedback](shipping/profile_meshfeedback_full_image_teensy_2026-12-22.md) / [O3](O3/profile_meshfeedback_teensy_2026-08-26.md) | [`mf_feedback_flush`](shipping/profile_meshfeedback_teensy_2026-12-17.md) | 🟢 57.089 (Δ +0.161) | 37.927 | 🟢 58.32 (13) | 🟢 0/2902 (0.00%) | 🟢 0/6688 (0%) | +34,144 B | +21,776 B | COM3 | 181 | ship 2026-12-22<br>O3 2026-08-26 02:10 |
| [RiverStones](shipping/profile_riverstones_full_image_teensy_2026-12-22.md) / [O3](O3/profile_riverstones_teensy_2026-12-15.md) | [`fx_shader_draw`](shipping/profile_riverstones_teensy_2026-12-17.md) | 🟢 56.582 (Δ -0.473) | 102.713 | 🟢 53.942 (2) | 🟢 0/1686 (0.00%) | 🟢 0/1669 (0.00%) | +36,936 B | +13,392 B | COM3 | 105 | ship 2026-12-22<br>O3 2026-12-15 08:01 |
| [GridWarp](shipping/profile_gridwarp_full_image_teensy_2026-12-22.md) | [`fx_shader_draw`](shipping/profile_gridwarp_teensy_2026-12-17.md) | 🟢 55.319 (Δ +2.870) | 87.983 | — | 🟢 0/966 (0.00%) | — | — | — | COM3 | 60 | ship 2026-12-22 |
| [IslamicStars](shipping/profile_islamicstars_full_image_teensy_2026-12-22.md) / [O3](O3/profile_islamicstars_teensy_2026-11-17.md) | [`is_timeline_step`](shipping/profile_islamicstars_teensy_2026-12-17.md) | 🟢 54.927 (Δ -0.074) | 21.514 | 🟢 57.095 (16) | 🟢 0/4894 (0.00%) | 🟢 0/4895 (0.00%) | +28,528 B | +9,456 B | COM4 | 306 | ship 2026-12-22<br>O3 2026-11-17 10:34 |
| [CurlFlow](shipping/profile_curlflow_full_image_teensy_2026-12-22.md) / [O3](O3/profile_curlflow_teensy_2026-12-16.md) | [`fx_shader_draw`](shipping/profile_curlflow_teensy_2026-12-17.md) | 🟢 54.504 (Δ +3.213) | 95.884 | 🟢 48.767 | 🟢 0/966 (0.00%) | 🟢 0/949 (0.00%) | +30,360 B | +9,120 B | COM3 | 60 | ship 2026-12-22<br>O3 2026-12-16 00:52 |
| [KaleidoscopeHexOil](shipping/profile_kaleidoscopehexoil_full_image_teensy_2026-12-22.md) / [O3](O3/profile_kaleidoscopehexoil_teensy_2026-08-26.md) | [`fx_shader_draw`](shipping/profile_kaleidoscopehexoil_teensy_2026-12-17.md) | 🟢 54.128 (Δ +1.980) | 84.602 | 🟢 38.94 (3) | 🟢 0/1686 (0.00%) | 🟢 0/2208 (0%) | +13,456 B | +10,608 B | COM4 | 105 | ship 2026-12-22<br>O3 2026-08-26 02:49 |
| [Raymarch](shipping/profile_raymarch_full_image_teensy_2026-12-22.md) / [O3](O3/profile_raymarch_teensy_2026-09-20.md) | [`rm_shader_draw`](shipping/profile_raymarch_teensy_2026-12-17.md) | 🟢 54.111 (Δ -0.498) | 105.865 | 🟢 56.04 | 🟢 0/486 (0.00%) | 🟢 0/1736 (0.00%) | +12,568 B | +7,904 B | COM3 | 30 | ship 2026-12-22<br>O3 2026-09-20 23:07 |
| [KaleidoscopeMelt](shipping/profile_kaleidoscopemelt_full_image_teensy_2026-12-22.md) | [`fx_shader_draw`](shipping/profile_kaleidoscopemelt_teensy_2026-12-17.md) | 🟢 54.106 (Δ +1.196) | 87.890 | — | 🟢 0/966 (0.00%) | — | — | — | COM3 | 60 | ship 2026-12-22 |
| [HopfFibration](shipping/profile_hopffibration_full_image_teensy_2026-12-22.md) / [O3](O3/profile_hopffibration_teensy_2026-08-26.md) | [`hf_render_trails`](shipping/profile_hopffibration_teensy_2026-12-17.md) | 🟢 53.564 (Δ -2.861) | 2.718 | 🟢 46.52 | 🟢 0/966 (0.00%) | 🟢 0/1088 (0%) | — | — | COM4 | 60 | ship 2026-12-22<br>O3 2026-08-26 01:27 |
| [ChromaticLichen](shipping/profile_chromaticlichen_full_image_teensy_2026-12-22.md) / [O3](O3/profile_chromaticlichen_architecture_teensy_2026-10-01.md) | [`fx_shader_draw`](shipping/profile_chromaticlichen_teensy_2026-12-17.md) | 🟢 53.133 (Δ +0.976) | 93.508 | 🟢 35.218 | 🟢 0/966 (0.00%) | 🟢 0/1096 (0.00%) | +15,264 B | +8,672 B | COM4 | 60 | ship 2026-12-22<br>O3 2026-10-01 09:51 |
| [CosmicEyeball](shipping/profile_cosmiceyeball_full_image_teensy_2026-12-22.md) / [O3](O3/profile_cosmiceyeball_teensy_2026-08-26.md) | [`fx_shader_draw`](shipping/profile_cosmiceyeball_teensy_2026-12-17.md) | 🟢 52.259 (Δ +23.229) | 88.593 | 🟢 22.97 | 🟢 0/966 (0.00%) | 🟢 0/1088 (0%) | +12,552 B | +10,320 B | COM4 | 60 | ship 2026-12-22<br>O3 2026-08-26 03:05 |
| [MindSplatter](shipping/profile_mindsplatter_full_image_teensy_2026-12-22.md) / [O3](O3/profile_mindsplatter_architecture_teensy_2026-10-01.md) | [`msp_draw_particles`](shipping/profile_mindsplatter_teensy_2026-12-17.md) | 🟢 52.107 (Δ -1.626) | 2.969 | 🟢 54.539 (8) | 🟢 0/1286 (0.00%) | 🟢 0/1736 (0.00%) | — | — | COM3 | 80 | ship 2026-12-22<br>O3 2026-10-01 09:22 |
| [RingSpin](shipping/profile_ringspin_full_image_teensy_2026-12-22.md) / [O3](O3/profile_ringspin_teensy_2026-09-24.md) | [`rs_draw_rings`](shipping/profile_ringspin_teensy_2026-12-17.md) | 🟢 51.290 (Δ +0.479) | 5.626 | 🟢 50.750 | 🟢 0/966 (0.00%) | 🟢 0/1087 (0.0%) | +15,400 B | +12,880 B | COM4 | 60 | ship 2026-12-22<br>O3 2026-09-24 20:18 |
| [KaleidoscopeFlowers](shipping/profile_kaleidoscopeflowers_full_image_teensy_2026-12-22.md) / [O3](O3/profile_kaleidoscopeflowers_teensy_2026-08-26.md) | [`fx_shader_draw`](shipping/profile_kaleidoscopeflowers_teensy_2026-12-17.md) | 🟢 50.858 (Δ +3.273) | 78.052 | 🟢 33.38 (4) | 🟢 0/2774 (0.00%) | 🟢 0/4128 (0%) | +14,576 B | +11,712 B | COM3 | 173 | ship 2026-12-22<br>O3 2026-08-26 03:03 |
| [DreamBalls](shipping/profile_dreamballs_full_image_teensy_2026-12-22.md) / [O3](O3/profile_dreamballs_teensy_2026-08-26.md) | [`db_timeline_step`](shipping/profile_dreamballs_teensy_2026-12-17.md) | 🟢 50.798 (Δ -0.097) | 63.239 | 🟢 34.32 (11) | 🟢 0/3206 (0.00%) | 🟢 0/3648 (0%) | +26,896 B | +12,352 B | COM3 | 200 | ship 2026-12-22<br>O3 2026-08-26 02:19 |
| [ForkFest](shipping/profile_forkfest_full_image_teensy_2026-12-22.md) | [`ff_render`](shipping/profile_forkfest_teensy_2026-12-17.md) | 🟢 50.611 (Δ +3.977) | 7.576 | — | 🟢 0/966 (0.00%) | — | — | — | COM4 | 60 | ship 2026-12-22 |
| [MermaidSkin](shipping/profile_mermaidskin_full_image_teensy_2026-12-22.md) / [O3](O3/profile_mermaidskin_teensy_2026-08-26.md) | [`fx_shader_draw`](shipping/profile_mermaidskin_teensy_2026-12-17.md) | 🟢 49.759 (Δ +1.272) | 79.797 | 🟢 54.55 | 🟢 0/966 (0.00%) | 🟢 0/1088 (0%) | +16,544 B | +11,952 B | COM4 | 60 | ship 2026-12-22<br>O3 2026-08-26 02:43 |
| [Iridescence](shipping/profile_iridescence_full_image_teensy_2026-12-22.md) | [`fx_shader_draw`](shipping/profile_iridescence_teensy_2026-12-17.md) | 🟢 49.758 (Δ +0.663) | 100.208 | — | 🟢 0/966 (0.00%) | — | — | — | COM3 | 60 | ship 2026-12-22 |
| [BZReactionDiffusion](shipping/profile_bzreactiondiffusion_full_image_teensy_2026-12-22.md) / [O3](O3/profile_bzreactiondiffusion_teensy_2026-08-26.md) | [`bz_render`](shipping/profile_bzreactiondiffusion_teensy_2026-12-17.md) | 🟢 49.329 (Δ +0.071) | 136.939 | 🟢 48.65 | 🟢 0/966 (0.00%) | 🟢 0/2048 (0%) | +12,760 B | +10,224 B | COM4 | 60 | ship 2026-12-22<br>O3 2026-08-26 01:16 |
| [Involution](shipping/profile_involution_full_image_teensy_2026-12-22.md) | [`fx_shader_draw`](shipping/profile_involution_teensy_2026-12-17.md) | 🟢 48.658 (Δ +0.749) | 99.154 | — | 🟢 0/966 (0.00%) | — | — | — | COM3 | 60 | ship 2026-12-22 |
| [KaleidoscopeHexBright](shipping/profile_kaleidoscopehexbright_full_image_teensy_2026-12-22.md) / [O3](O3/profile_kaleidoscopehexbright_teensy_2026-08-26.md) | [`fx_shader_draw`](shipping/profile_kaleidoscopehexbright_teensy_2026-12-17.md) | 🟢 48.316 (Δ +2.553) | 75.151 | 🟢 32.41 (3) | 🟢 0/1686 (0.00%) | 🟢 0/2368 (0%) | +14,520 B | +11,712 B | COM4 | 105 | ship 2026-12-22<br>O3 2026-08-26 03:14 |
| [GSReactionDiffusion](shipping/profile_gsreactiondiffusion_full_image_teensy_2026-12-22.md) / [O3](O3/profile_gsreactiondiffusion_teensy_2026-09-30.md) | [`grd_render`](shipping/profile_gsreactiondiffusion_teensy_2026-12-17.md) | 🟢 48.058 (Δ +0.374) | 132.875 | 🔴 279.686 | 🟢 0/966 (0.00%) | 🔴 538/538 (100.00%) | +16,024 B | +10,832 B | COM4 | 60 | ship 2026-12-22<br>O3 2026-09-30 19:15 |
| [LiquidWindows](shipping/profile_liquidwindows_full_image_teensy_2026-12-22.md) | [`fx_shader_draw`](shipping/profile_liquidwindows_teensy_2026-12-17.md) | 🟢 47.886 (Δ +1.271) | 76.776 | — | 🟢 0/966 (0.00%) | — | — | — | COM3 | 60 | ship 2026-12-22 |
| [KaleidoscopeSmooth](shipping/profile_kaleidoscopesmooth_full_image_teensy_2026-12-22.md) / [O3](O3/profile_kaleidoscopesmooth_architecture_teensy_2026-10-01.md) | [`fx_shader_draw`](shipping/profile_kaleidoscopesmooth_teensy_2026-12-17.md) | 🟢 46.273 (Δ -4.981) | 75.699 | 🟢 30.314 (4) | 🟢 0/3846 (0.00%) | 🟢 0/4137 (0.00%) | +15,048 B | +8,624 B | COM4 | 240 | ship 2026-12-22<br>O3 2026-10-01 11:19 |
| [DisplacementField](shipping/profile_displacementfield_full_image_teensy_2026-12-22.md) / [O3](O3/profile_displacementfield_teensy_2026-09-19.md) | [`df_timeline_step`](shipping/profile_displacementfield_teensy_2026-12-17.md) | 🟢 45.315 (Δ +0.691) | 20.662 | 🟢 57.45 | 🟢 0/1942 (0.00%) | 🟢 0/1088 (0%) | +25,856 B | +22,144 B | COM4 | 121 | ship 2026-12-22<br>O3 2026-09-19 22:19 |
| [GridWorms](shipping/profile_gridworms_full_image_teensy_2026-12-22.md) | [`fx_shader_draw`](shipping/profile_gridworms_teensy_2026-12-17.md) | 🟢 45.021 (Δ +3.541) | 65.743 | — | 🟢 0/966 (0.00%) | — | — | — | COM3 | 60 | ship 2026-12-22 |
| [Galaxies](shipping/profile_galaxies_full_image_teensy_2026-12-22.md) | [`gx_particle_step`](shipping/profile_galaxies_teensy_2026-12-17.md) | 🟢 43.511 (Δ +0.007) | 4.631 | — | 🟢 0/966 (0.00%) | — | — | — | COM3 | 60 | ship 2026-12-22 |
| [MobiusGrid](shipping/profile_mobiusgrid_full_image_teensy_2026-12-22.md) / [O3](O3/profile_mobiusgrid_teensy_2026-08-26.md) | [`fx_shader_draw`](shipping/profile_mobiusgrid_teensy_2026-12-17.md) | 🟢 39.038 (Δ -0.638) | 68.415 | 🟢 21.44 (3) | 🟢 0/1686 (0.00%) | 🟢 0/2688 (0%) | +13,448 B | +10,560 B | COM4 | 105 | ship 2026-12-22<br>O3 2026-08-26 01:30 |
| [GridSpace](shipping/profile_gridspace_full_image_teensy_2026-12-22.md) / [O3](O3/profile_gridspace_teensy_2026-08-26.md) | [`fx_shader_draw`](shipping/profile_gridspace_teensy_2026-12-17.md) | 🟢 37.725 (Δ +1.732) | 60.071 | 🟢 25.39 | 🟢 0/966 (0.00%) | 🟢 0/1088 (0%) | +14,424 B | +11,712 B | COM3 | 60 | ship 2026-12-22<br>O3 2026-08-26 02:33 |
| [AlienCore](shipping/profile_aliencore_full_image_teensy_2026-12-22.md) / [O3](O3/profile_aliencore_teensy_2026-08-26.md) | [`fx_shader_draw`](shipping/profile_aliencore_teensy_2026-12-17.md) | 🟢 37.394 (Δ -2.691) | 63.879 | 🟢 20.10 | 🟢 0/966 (0.00%) | 🟢 0/1088 (0%) | +13,648 B | +11,440 B | COM4 | 60 | ship 2026-12-22<br>O3 2026-08-26 02:30 |
| [NeuralStorm](shipping/profile_neuralstorm_full_image_teensy_2026-12-22.md) | [`ns_trails`](shipping/profile_neuralstorm_teensy_2026-12-17.md) | 🟢 34.895 (Δ -0.933) | 102.250 | — | 🟢 0/1158 (0.00%) | — | — | — | COM4 | 72 | ship 2026-12-22 |
| [Comets](shipping/profile_comets_full_image_teensy_2026-12-22.md) / [O3](O3/profile_comets_teensy_2026-08-26.md) | [`cm_draw_trail`](shipping/profile_comets_teensy_2026-12-17.md) | 🟢 33.307 (Δ +1.290) | 8.090 | 🟢 28.71 (13) | 🟢 0/1926 (0.00%) | 🟢 0/4128 (0%) | +15,432 B | +12,944 B | COM4 | 120 | ship 2026-12-22<br>O3 2026-08-26 02:02 |
| [GnomonicStars](shipping/profile_gnomonicstars_full_image_teensy_2026-12-22.md) / [O3](O3/profile_gnomonicstars_teensy_2026-08-26.md) | [`gn_draw_stars`](shipping/profile_gnomonicstars_teensy_2026-12-17.md) | 🟢 32.818 (Δ +0.555) | 17.637 | 🟢 26.29 | 🟢 0/966 (0.00%) | 🟢 0/1088 (0%) | +12,184 B | +11,104 B | COM4 | 60 | ship 2026-12-22<br>O3 2026-08-26 01:22 |
| [HankinSolids](shipping/profile_hankinsolids_full_image_teensy_2026-12-22.md) / [O3](O3/profile_hankinsolids_teensy_2026-09-28.md) | [`hk_timeline_step`](shipping/profile_hankinsolids_teensy_2026-12-17.md) | 🟢 31.505 (Δ -0.154) | 22.823 | 🟢 32.865 (18) | 🟢 0/2726 (0.00%) | 🟢 0/4137 (0.00%) | +17,088 B | +2,144 B | COM4 | 170 | ship 2026-12-22<br>O3 2026-09-28 16:45 |
| [Fishbowl](shipping/profile_fishbowl_full_image_teensy_2026-12-22.md) / [O3](O3/profile_fishbowl_teensy_2026-08-26.md) | [`fish_build_vertices`](shipping/profile_fishbowl_teensy_2026-12-17.md) | 🟢 28.860 (Δ -0.027) | 3.658 | 🟢 21.29 | 🟢 0/966 (0.00%) | 🟢 0/1088 (0%) | — | — | COM4 | 60 | ship 2026-12-22<br>O3 2026-08-26 01:18 |
| [PetalFlow](shipping/profile_petalflow_full_image_teensy_2026-12-22.md) / [O3](O3/profile_petalflow_teensy_2026-08-26.md) | [`pf_draw_rings`](shipping/profile_petalflow_teensy_2026-12-17.md) | 🟢 25.678 (Δ -0.197) | 21.352 | 🟢 10.77 | 🟢 0/486 (0.00%) | 🟢 0/1088 (0%) | +22,272 B | +21,008 B | COM4 | 30 | ship 2026-12-22<br>O3 2026-08-26 01:32 |
| [SphericalHarmonics](shipping/profile_sphericalharmonics_full_image_teensy_2026-12-22.md) / [O3](O3/profile_sphericalharmonics_teensy_2026-08-26.md) | [`sh_rasterize`](shipping/profile_sphericalharmonics_teensy_2026-12-17.md) | 🟢 12.709 (Δ +0.097) | 22.535 | 🟢 11.70 (24) | 🟢 0/1542 (0.00%) | 🟢 0/3488 (0%) | +8,016 B | +6,400 B | COM4 | 96 | ship 2026-12-22<br>O3 2026-08-26 01:57 |

## Memory captures

[Arena high-water snapshots (July 2026, host probe)](memory/arena_high_water.md) come from a host
probe and are independent of the on-device timing tables.

## Historical fixed-preset captures

Historical fixed opt-in captures; these do not change the normal firmware
roster ranking. Triangular has since been removed.

| Preset | Dominant scope | Ship peak ms | O3 peak ms | Ship spilled | O3 spilled | FLASH Δ | ITCM Δ | Captured |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| HyperLattice Triangular (supporting artifact removed) | `hl_shader_draw` | 🔴 134.620 | 🔴 141.587 | 🔴 441/441 (100%) | 🔴 366/366 (100%) | +10,440 B | +8,208 B | ship 2026-09-27 21:59<br>O3 2026-09-27 22:01 |
| HyperLattice Octet 3D | `hl_shader_draw` | 🔴 96.869 | 🔴 95.710 | 🔴 548/548 (100%) | 🔴 548/548 (100%) | +11,688 B | +8,128 B | ship 2026-09-27 22:50<br>O3 2026-09-27 22:53 |

Octet 3D refreshed on 2026-09-27 after the single-owner strut correction.
These fixed-preset captures retain the original oscillating camera path.
The earlier Octet measurements (supporting artifact removed)
record 3D shipping peak 103.733 ms (548/548 spills) before that correction.
The 4D capture remains historical: 549.828 ms peak, 120/120 spills,
captured 2026-09-27 at 22:18, with no global-O3 twin. Later 4D global-O3
results appear in the [Octet optimization supplement](#octet-optimization-supplement).

Cubic Wide Flight (supporting artifact removed)
has a separate fixed-preset shipping check: peak 50.804 ms, 0/616 spills,
captured 2026-09-27 22:25.

## HyperLattice shipping segment

Earlier shipping-profile segment on COM4. The canonical
[report](shipping/profile_hyperlattice_teensy_2026-12-17.md#per-preset-table) gives the observed entry buckets
and validation diagnostics. The fixed-preset supplements below retain their
historical source snapshots and do not describe current shipping performance.

## Octet optimization supplement

Historical captures: [2026-09-27 shipping](shipping/profile_hyperlattice_octet_teensy_2026-09-27.md),
[2026-09-27 global-O3](O3/profile_hyperlattice_octet_teensy_2026-09-27.md),
[2026-09-28 global-O3 (index 2 at capture time)](O3/profile_hyperlattice_octet_preset3_teensy_2026-09-28.md),
and [2026-09-28 global-O3 (index 4 at capture time)](O3/profile_hyperlattice_octet_preset5_teensy_2026-09-28.md).

| Preset | Ship peak ms | O3 peak ms | Ship spilled | O3 spilled | FLASH code Δ | ITCM Δ | Captured |
|---|---:|---:|---:|---:|---:|---:|---|
| [Octet 4D (index 3 at capture time)](shipping/profile_hyperlattice_octet4d_teensy_2026-09-28.md) | 🔴 143.318 | — | 🔴 233/233 (100.00%) | — | — | — | ship 2026-09-28 09:53 |
| [Octet 3D (index 2 at capture time)](shipping/profile_hyperlattice_octet_preset3_teensy_2026-09-28.md) | 🟢 45.688 | — | 🟢 0/1096 (0.00%) | — | — | — | ship 2026-09-28 09:56 |
| [Octet wide (index 4 at capture time)](shipping/profile_hyperlattice_octet_preset5_teensy_2026-09-28.md) | 🟢 45.242 | — | 🟢 0/1096 (0.00%) | — | — | — | ship 2026-09-28 09:53 |

Updated 2026-09-28 09:53–09:56 after the Octet 58 ms Tiers 1–2 (`1bb522211`). Opt-in held presets, startup excluded; 4D on COM3, 3D on COM4. Earlier optimization and 4D evidence (supporting artifact removed). No global-O3 twins or size deltas were captured for this code.

## Shell flight supplement

Sphere-only renderer; two authored fixed presets on COM4, startup excluded. [Shipping report](shipping/profile_hyperlattice_shell_flight_teensy_2026-09-29.md) and [global-O3 report](O3/profile_hyperlattice_shell_flight_teensy_2026-09-29.md).

| Preset | Ship peak ms | O3 peak ms | Ship spilled | O3 spilled | FLASH Δ | ITCM Δ | Captured local |
|---|--:|--:|--:|--:|--:|--:|---|
| Shell Flight (index 5 at capture time) | 🔴 123.553 | 🔴 117.363 | 🔴 228/228 (100.00%) | 🔴 228/228 (100.00%) | +13,352 B | +4,736 B | ship 2026-09-29 08:03<br>O3 2026-09-29 08:04 |
| Shell Close Flight (index 6 at capture time) | 🔴 125.186 | 🔴 121.337 | 🔴 228/228 (100.00%) | 🔴 228/228 (100.00%) | +13,352 B | +4,736 B | ship 2026-09-29 08:06<br>O3 2026-09-29 08:07 |

## Earlier captures

[Knotwork Crumble baseline](shipping/profile_knotwork_crumble_baseline_teensy_2026-12-17.md) records the preceding 198-second show.

[Knotwork five-preset capture](shipping/profile_knotwork_five_presets_teensy_2026-12-11.md).

[Historical IslamicStars TS4 comparison](O3/profile_islamicstars_historical_ts4_teensy_2026-09-28.md).

Preserved snapshots: the 2026-10-01 shipping architecture captures (superseded by the
current canonical captures) and the canonical O3 captures that predate the paired architecture O3 rows.

- MindSplatter: [shipping architecture 2026-10-01](shipping/profile_mindsplatter_architecture_teensy_2026-10-01.md), [O3 2026-08-26](O3/profile_mindsplatter_teensy_2026-08-26.md).
- HyperLattice: [shipping architecture 2026-10-01](shipping/profile_hyperlattice_architecture_teensy_2026-10-01.md), [O3 2026-09-27](O3/profile_hyperlattice_teensy_2026-09-27.md).
- ChromaticLichen: [shipping architecture 2026-10-01](shipping/profile_chromaticlichen_architecture_teensy_2026-10-01.md), [O3 2026-08-26](O3/profile_chromaticlichen_teensy_2026-08-26.md).
- KaleidoscopeSmooth: [shipping architecture 2026-10-01](shipping/profile_kaleidoscopesmooth_architecture_teensy_2026-10-01.md), [O3 2026-08-26](O3/profile_kaleidoscopesmooth_teensy_2026-08-26.md).

## Artifact retention and source reachability

The shipping, global-O3 and excluded report sets and their indexes, the memory
snapshot, and the source revision crosswalk are checked in.
Raw captures, source patches, build logs, ELF/map files and experimental campaign
artifacts are local outputs; they are no longer retained in this archive.
The profile wrapper writes these outputs under ignored `build/prof/`.
Historical hashes identify captures but do not guarantee reproducible source.

The historical landed IDs below resolve to published-branch source trees through
[source_revisions.json](source_revisions.json), using `published_commit` when
present and otherwise `current_commit`.

Octet capture tip `1bb522211` is unpublished; landed `35f0348b7` has an
identical tree. The three Tier commits `29305dfe2`, `f130ee632` and
`1bb522211` landed patch-identical as `dac3ddde3`, `c88880d53` and
`35f0348b7`, respectively. Per-report capture tips retain their original
source identity.

Capture `d25dd85dee17` maps to landed `064cc88a5`; only test headers differ,
with no firmware-relevant tree difference. Capture `0156d0d7490355` maps to
landed `2b9b2a15c`. Capture `7baf3cc4307` maps to landed `35420268b` on a
different base (319 differing files); it cannot be treated as the same tree.
Capture `17390a7a1` is unpublished: it is `d8bfc08f7` plus one profiling scope.
Capture `0df961b818ae` is unrecoverable. The unpublished capture hashes
are not reachable from the published branch. The historical KaleidoscopeSmooth shipping
capture additionally used an unretained source patch, so its recorded base
and patch hash cannot reconstruct the captured source from a fresh clone.

For the 2026-08-26 O3 cycler captures, the parser counted the unmarked
startup run as an extra entry 0. Their parenthesized entry counts are the
authored preset count plus one, except SphericalHarmonics, whose mode markers
start at 1 and whose entry count equals its authored preset count. Raw logs
are no longer available to rederive these buckets.

Experimental clock characterization: [GnomonicStars bounded-channel comparison](shipping/profile_gnomonicstars_clock_experiment_teensy_2026-10-07.md). Historical matched clock measurements at the recorded sources; the current canonical report measures shipping bounded channel phases.

Integer direct-AA validation: [ShapeShifter paired capture](shipping/profile_shapeshifter_integer_aa_teensy_2026-10-10.md). Both images preserve 16 fps throughout the cycle.

## Retired effect profiles

- [Jade Filigree](retired/profile_jadefiligree_teensy_2026-11-19.md)
- [Ember Tracery](retired/profile_embertracery_teensy_2026-11-19.md)

## Effects excluded from the Phantasm image

KaleidoscopeStainedGlass and RingShower remain in the full roster; their rows retain their archived measurements.

| Effect | Dominant scope | Peak ms | Spilled | Captured |
|---|---|--:|--:|---|
| [Elemental](excluded/profile_elemental_teensy_2026-12-21.md) | Full draw | 🟢 56.513 | 🟢 0/2398 (0.00%) | 2026-12-21 12:15 |
| [Elemental baseline](excluded/profile_elemental_baseline_teensy_2026-12-21.md) | Full draw | 🔴 126.326 | 🔴 1295/1614 (80.24%) | 2026-12-21 10:54 |
| [KaleidoscopeStainedGlass selective o3](excluded/profile_kaleidoscopestainedglass_selective_o3_teensy_2026-10-06.md) | `fx_shader_draw` | 🟢 43.00 | 🟢 0/1087 (0.00%) | 2026-10-06 18:50 |
| [KaleidoscopeStainedGlass global o3](excluded/profile_kaleidoscopestainedglass_global_o3_teensy_2026-08-26.md) | `fx_shader_draw` | 🟢 46.99 | 🟢 0/1088 (0%) | 2026-08-26 02:51 |
| [RingShower selective o3](excluded/profile_ringshower_selective_o3_teensy_2026-10-06.md) | `rsh_draw_rings` | 🟢 4.32 | 🟢 0/1087 (0.00%) | 2026-10-06 18:20 |
| [RingShower global o3](excluded/profile_ringshower_global_o3_teensy_2026-08-26.md) | `rsh_draw_rings` | 🟢 3.86 | 🟢 0/1088 (0%) | 2026-08-26 01:36 |

Low-resolution-only (96×20) effects:

| Effect | Dominant scope | Peak ms | Spilled | Captured |
|---|---|--:|--:|---|
| [MobiusRings Hole A/B](excluded/profile_mobiusrings_teensy_2026-10-13.md) | `mr_draw_grid` | 🟢 12.30 | 🟢 0/1088 (0.00%) | 2026-10-13 |

Dynamo and Thrusters are also low-resolution only and have no report here.

## Temporal sampling comparison

[GridSpace matched A/B](shipping/profile_gridspace_teensy_2026-10-17.md) preserves the historical same-source temporal-on/off measurements. Current shipping timing is in the full-image table above.

## Palette-pattern recipe qualification

[GridSpace recipe overrides, 2026-10-29](shipping/profile_gridspace_palette_patterns_teensy_2026-10-29.md) under the segmented driver. Complete counter windows include setup; red startup-only rows can meet the separate 250 ms handoff budget. Ordinary GridSpace shipping numbers above are unchanged.

| Recipe | Peak ms | Spilled | Captured local |
|---|--:|--:|---|
| Single noise / hue / baked | 🟢 58.221 | 🟢 0/1088 (0.00%) | 2026-10-29 11:42 |
| Directional sine / opacity / direct | 🟢 46.303 | 🟢 0/1088 (0.00%) | 2026-10-29 11:45 |
| Smooth grid / lightness lift / direct | 🟢 59.895 | 🟢 0/1088 (0.00%) | 2026-10-29 11:44 |
| Interference / hue / direct | 🟢 55.702 | 🟢 0/1088 (0.00%) | 2026-10-29 11:49 |
| Octave noise / lightness lift / direct | 🔴 109.018 | 🔴 352/352 (100.00%) | 2026-10-29 11:47 |
| Single noise / lightness lift / direct | 🔴 70.284 | 🔴 1/1088 (0.09%) | 2026-10-29 11:51 |
| Octave noise / lightness lift / baked | 🔴 76.126 | 🔴 271/544 (49.82%) | 2026-10-29 11:55 |
| Single noise / hue / direct | 🔴 66.274 | 🔴 1/1088 (0.09%) | 2026-10-29 11:58 |
| Octave noise / hue / baked | 🔴 64.235 | 🔴 1/1088 (0.09%) | 2026-10-29 12:01 |
| Octave noise / opacity / baked | 🟢 58.521 | 🟢 0/1088 (0.00%) | 2026-10-29 12:03 |
| Single noise / lightness lift / baked | 🔴 63.194 | 🔴 1/1088 (0.09%) | 2026-10-29 11:59 |

## Refreshing a full sweep

Keep the paired logs and qualification record for each complete sweep.
Add a dated report and CSV here. Update the summary above, including the
previous comparison, and point the first full-image CSV link at the new file.
Keep focused captures separate. Each historical scope and O3 result stays
with its original image.

From the Holosphere root, set `CURRENT` and `PRIOR` to the two evidence
directories containing `qualification.json` and the logs. Set `SCOPES` to
the instrumented capture directory and `DAYDREAM` to the paired checkout.
Run these commands with those paths in place of the names.

```sh
node scripts/check_profiles.mjs --sync
python tools/phantasm_report.py CURRENT --previous PRIOR --profiles SCOPES --output DAYDREAM/tools/profiler.json
node scripts/check_profiles.mjs --daydream DAYDREAM
```

Review both indexes and the generated [shipping profiles](shipping/README.md).
Commit them with the report and CSV. Commit the matching `daydream/tools/profiler.json`
in Daydream so the hosted Profiler receives the same data on deployment.
