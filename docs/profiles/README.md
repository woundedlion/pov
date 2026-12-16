# On-device effect profiles — Teensy 4.0, segmented mode

On-device timing for the **47 effects in the Phantasm image**, captured on
bench-attached Teensy 4.0 boards with the real segmented POV driver
(`POVSegmented<288, 4, 480>`), DMA LEDs, and live flywheel/DMA ISRs. Each display window uses one 288×144 image quadrant (about 10,368 pixels).
MeshFeedback renders the full 41,472-pixel canvas for feedback. The 62.5 ms
display window makes cadence quantize to 16, 8, 5.3 fps, and below.

Shipping reports cover all 47 effects with 47 completed captures.

Recorded capture revisions retain their original IDs. The
[source revision crosswalk](source_revisions.json) preserves each one-to-one
metadata rewrite in `current_commit`. For a published-branch source tree, use
`published_commit` when present, otherwise `current_commit`; these commits have
identical trees. Targets `013bf2db1b`, `449e8f9c5f` and `75bd9d5f4b`
resolve only from retained local branches. None has an identical-tree twin on
the published branch.

The current Profile harness captures ISR counters and their timestamp together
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

The default profiling epoch is one hour. Images built before 2026-10-11
(`e70ec46de`) ignored `HS_PROFILE_EPOCH_REVS`, so older reports listing an
override ran on the default epoch.

Timing sets contain one canonical report per effect, with optional supplemental
reports identified by underscore-separated variant suffixes before `_teensy_`.
Each effect/variant pair has one dated report per set. Supplemental reports use
the same title, date, section, roster, and index checks as canonical reports;
they do not satisfy the required canonical shipping coverage. The linked
October 17 GridSpace comparison retains its original filename without a variant
suffix and is treated as the `temporal_comparison` supplement.

### Shipping selective-O3

The [`profile` report set](shipping/README.md) uses the shipping `-Os` image
with landed `HS_O3` hot-loop regions active.

### Global-O3 reference

The [`profile_o3` report set](O3/README.md) replaces `-Os` with global `-O3`;
both images share the base `-ffast-math -fno-finite-math-only` flags. It is a
single-effect optimization ceiling, not a shippable full-roster image.

## Shipping/O3 captures

Rows rank by in-show shipping spill fraction, then in-show live peak render. Shipping peak and spilled exclude setup frame 1, listed separately; subsequent transitions remain included. Both peaks are render, never wall time; spilled counts frames exceeding 62.5 ms.
Shipping colours are binary: 🟢 zero spill; 🔴 any spill. IslamicStars O3 is a historical capture of the same 306-second show budget on its recorded source revision.
CurlFlow (60 seconds) and RiverStones (105 seconds) each use the same show scope and source revision in both configurations.
Other O3 columns retain their original historical acquisition scopes, values
and colours; they have not been reanalyzed to the current show scope. O3 code-size
deltas and timestamps belong to each O3 capture's original source pair, including
MeshFeedback's adjacent-source pair and GSReactionDiffusion's pre-optimization pair.

The earlier [bidirectional Filigree capture](shipping/profile_filigree_bidirectional_teensy_2026-11-20.md) includes both transition directions.

| Effect | Dominant scope | Ship peak steady ms | Ship setup frame 1 ms | O3 peak ms | Ship spilled | O3 spilled | FLASH code Δ | ITCM Δ | Ship board | Ship show s | Captured |
|---|---|--:|--:|--:|--:|--:|--:|--:|---|--:|---|
| [ShapeShifter](shipping/profile_shapeshifter_teensy_2026-12-16.md) / [O3](O3/profile_shapeshifter_teensy_2026-09-25.md) § ● | `ss_draw_all`<br>worst: 8, 58.750 ms / 16 fps | 🟢 58.750 (9) | 80.798 | 🟢 60.05 (9) | 🟢 0/4290 (0.00%) | 🟢 0/2457 (0.00%) | +29,288 B | +24,496 B | COM4 | 269 | ship 2026-12-16 07:48<br>O3 2026-09-25 07:29 |
| [IslamicStars](shipping/profile_islamicstars_teensy_2026-12-16.md) / [O3](O3/profile_islamicstars_teensy_2026-11-17.md) § ● | `is_timeline_step`<br>worst: dodecahedron_hk35_ambo_hk62_ambo_relax_hk42, 57.753 ms / 16 fps | 🟢 57.753 (16) | 17.325 | 🟢 57.095 (16) | 🟢 0/4879 (0.00%) | 🟢 0/4895 (0.00%) | +28,528 B | +9,456 B | COM3 | 306 | ship 2026-12-16 07:42<br>O3 2026-11-17 10:34 |
| [RiverStones](shipping/profile_riverstones_teensy_2026-12-14.md) / [O3](O3/profile_riverstones_teensy_2026-12-15.md) § ● | `fx_shader_draw`<br>river-stones → river-stones-2, 56.479 ms / 16 fps | 🟢 56.479 (2) | 68.503 | 🟢 53.942 (2) | 🟢 0/1670 (0.00%) | 🟢 0/1669 (0.00%) | +36,936 B | +13,392 B | COM3 | 105 | ship 2026-12-14 23:34<br>O3 2026-12-15 08:01 |
| [HyperLattice](shipping/profile_hyperlattice_teensy_2026-12-13.md) / [O3](O3/profile_hyperlattice_architecture_teensy_2026-10-01.md) § ● | `hl_shader_draw`<br>worst: octet-4d-flight, 56.299 ms / 16 fps | 🟢 56.299 (9) | 46.475 | 🟢 36.975 (3) | 🟢 0/5423 (0.00%) | 🟢 0/2696 (0.00%) | +9,616 B | +4,912 B | COM3 | 340 | ship 2026-12-13 11:37<br>O3 2026-10-01 09:26 |
| [MeshFeedback](shipping/profile_meshfeedback_teensy_2026-12-13.md) / [O3](O3/profile_meshfeedback_teensy_2026-08-26.md) § ● | `mf_feedback_flush`<br>worst: WigglingWormhole, 56.122 ms / 16 fps | 🟢 56.122 (12) | 31.967 | 🟢 58.32 (13) | 🟢 0/2887 (0.00%) | 🟢 0/6688 (0%) | +34,144 B | +21,776 B | COM4 | 181 | ship 2026-12-13 11:30<br>O3 2026-08-26 02:10 |
| [AshCloud](shipping/profile_ashcloud_teensy_2026-12-13.md) / [O3](O3/profile_ashcloud_teensy_2026-08-26.md) ● | `fx_shader_draw` | 🟢 55.015 | 84.513 | 🔴 79.81 | 🟢 0/950 (0.00%) | 🔴 544/544 (100%) | +16,608 B | +12,112 B | COM3 | 60 | ship 2026-12-13 11:43<br>O3 2026-08-26 02:45 |
| [JewelMelt](shipping/profile_jewelmelt_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 54.139 | 83.514 | — | 🟢 0/949 (0.00%) | — | — | — | COM4 | 60 | ship 2026-12-13 12:38 |
| [Raymarch](shipping/profile_raymarch_teensy_2026-12-13.md) / [O3](O3/profile_raymarch_teensy_2026-09-20.md) ● | `rm_shader_draw` | 🟢 53.974 | 97.132 | 🟢 56.04 | 🟢 0/470 (0.00%) | 🟢 0/1736 (0.00%) | +12,568 B | +7,904 B | COM4 | 30 | ship 2026-12-13 11:47<br>O3 2026-09-20 23:07 |
| [Millefiori](shipping/profile_millefiori_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 53.196 | 83.050 | — | 🟢 0/950 (0.00%) | — | — | — | COM3 | 60 | ship 2026-12-13 11:30 |
| [RingSpin](shipping/profile_ringspin_teensy_2026-12-13.md) / [O3](O3/profile_ringspin_teensy_2026-09-24.md) ● | `rs_draw_rings` | 🟢 52.066 | 3.324 | 🟢 50.750 | 🟢 0/948 (0.00%) | 🟢 0/1087 (0.0%) | +15,400 B | +12,880 B | COM4 | 60 | ship 2026-12-13 11:49<br>O3 2026-09-24 20:18 |
| [BZReactionDiffusion](shipping/profile_bzreactiondiffusion_teensy_2026-12-13.md) / [O3](O3/profile_bzreactiondiffusion_teensy_2026-08-26.md) ● | `bz_render` | 🟢 51.873 | 90.616 | 🟢 48.65 | 🟢 0/950 (0.00%) | 🟢 0/2048 (0%) | +12,760 B | +10,224 B | COM3 | 60 | ship 2026-12-13 12:18<br>O3 2026-08-26 01:16 |
| [HopfFibration](shipping/profile_hopffibration_teensy_2026-12-16.md) / [O3](O3/profile_hopffibration_teensy_2026-08-26.md) ● | `hf_render_trails` | 🟢 51.487 | 0.691 | 🟢 46.52 | 🟢 0/945 (0.00%) | 🟢 0/1088 (0%) | +19,616 B | +18,272 B | COM4 | 60 | ship 2026-12-16 12:17<br>O3 2026-08-26 01:27 |
| [KaleidoscopeMelt](shipping/profile_kaleidoscopemelt_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 51.291 | 81.196 | — | 🟢 0/950 (0.00%) | — | — | — | COM4 | 60 | ship 2026-12-13 12:39 |
| [DreamBalls](shipping/profile_dreamballs_teensy_2026-12-13.md) / [O3](O3/profile_dreamballs_teensy_2026-08-26.md) § ● | `db_timeline_step`<br>worst: 9, 50.738 ms / 16 fps | 🟢 50.738 (10) | 48.002 | 🟢 34.32 (11) | 🟢 0/3188 (0.00%) | 🟢 0/3648 (0%) | +26,896 B | +12,352 B | COM4 | 200 | ship 2026-12-13 11:40<br>O3 2026-08-26 02:19 |
| [GridWarp](shipping/profile_gridwarp_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 50.190 | 77.839 | — | 🟢 0/949 (0.00%) | — | — | — | COM3 | 60 | ship 2026-12-13 11:52 |
| [Filigree](shipping/profile_filigree_teensy_2026-12-13.md) § ● | `fx_shader_draw`<br>worst: ember-lattice → jade-weave, 50.127 ms / 16 fps | 🟢 50.127 (2) | 56.460 | — | 🟢 0/1665 (0.00%) | — | — | — | COM3 | 105 | ship 2026-12-13 12:10 |
| [CurlFlow](shipping/profile_curlflow_teensy_2026-12-16.md) / [O3](O3/profile_curlflow_teensy_2026-12-16.md) ● | `fx_shader_draw` | 🟢 49.764 | 83.061 | 🟢 48.767 | 🟢 0/949 (0.00%) | 🟢 0/949 (0.00%) | +30,360 B | +9,120 B | COM3 | 60 | ship 2026-12-16 00:40<br>O3 2026-12-16 00:52 |
| [KaleidoscopeHexOil](shipping/profile_kaleidoscopehexoil_teensy_2026-12-13.md) / [O3](O3/profile_kaleidoscopehexoil_teensy_2026-08-26.md) § ● | `fx_shader_draw`<br>worst: kaleidoscope-hex-oil-2, 48.834 ms / 16 fps | 🟢 48.834 (2) | 73.060 | 🟢 38.94 (3) | 🟢 0/1668 (0.00%) | 🟢 0/2208 (0%) | +13,456 B | +10,608 B | COM4 | 105 | ship 2026-12-13 12:18<br>O3 2026-08-26 02:49 |
| [GSReactionDiffusion](shipping/profile_gsreactiondiffusion_teensy_2026-12-13.md) / [O3](O3/profile_gsreactiondiffusion_teensy_2026-09-30.md) ● | `grd_render` | 🟢 47.409 | 24.664 | 🔴 279.686 | 🟢 0/945 (0.00%) | 🔴 538/538 (100.00%) | +16,024 B | +10,832 B | COM3 | 60 | ship 2026-12-13 12:27<br>O3 2026-09-30 19:15 |
| [MindSplatter](shipping/profile_mindsplatter_teensy_2026-12-16.md) / [O3](O3/profile_mindsplatter_architecture_teensy_2026-10-01.md) § ● | `msp_draw_particles`<br>Preset 7, 47.330 ms / 16 fps | 🟢 47.330 (8) | 0.631 | 🟢 54.539 (8) | 🟢 0/1263 (0.00%) | 🟢 0/1736 (0.00%) | +21,976 B | +17,200 B | COM4 | 80 | ship 2026-12-16 12:20<br>O3 2026-10-01 09:22 |
| [KaleidoscopeMandala](shipping/profile_kaleidoscopemandala_teensy_2026-12-13.md) / [O3](O3/profile_kaleidoscopemandala_teensy_2026-08-26.md) § ● | `fx_shader_draw`<br>worst: wave-mirror → cup-hue, 47.014 ms / 16 fps | 🟢 47.014 (2) | 67.390 | 🟢 36.86 (3) | 🟢 0/1663 (0.00%) | 🟢 0/2368 (0%) | +13,656 B | +11,440 B | COM3 | 105 | ship 2026-12-13 11:23<br>O3 2026-08-26 03:17 |
| [MermaidSkin](shipping/profile_mermaidskin_teensy_2026-12-13.md) / [O3](O3/profile_mermaidskin_teensy_2026-08-26.md) ● | `fx_shader_draw` | 🟢 46.506 | 69.025 | 🟢 54.55 | 🟢 0/948 (0.00%) | 🟢 0/1088 (0%) | +16,544 B | +11,952 B | COM3 | 60 | ship 2026-12-13 11:41<br>O3 2026-08-26 02:43 |
| [ChromaticLichen](shipping/profile_chromaticlichen_teensy_2026-12-13.md) / [O3](O3/profile_chromaticlichen_architecture_teensy_2026-10-01.md) ● | `fx_shader_draw` | 🟢 46.013 | 67.935 | 🟢 35.218 | 🟢 0/948 (0.00%) | 🟢 0/1096 (0.00%) | +15,264 B | +8,672 B | COM3 | 60 | ship 2026-12-13 11:39<br>O3 2026-10-01 09:51 |
| [Knotwork](shipping/profile_knotwork_teensy_2026-12-15.md) § ● | `fx_shader_draw`<br>worst: `dodeca-gothic` (3), 45.401 ms / 16 fps | 🟢 45.401 (6) | 78.271 | — | 🟢 0/2143 (0.00%) | — | — | — | COM3 | 135 | ship 2026-12-15 07:54 |
| [Iridescence](shipping/profile_iridescence_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 45.354 | 83.232 | — | 🟢 0/949 (0.00%) | — | — | — | COM3 | 60 | ship 2026-12-13 11:57 |
| [Involution](shipping/profile_involution_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 45.107 | 81.591 | — | 🟢 0/949 (0.00%) | — | — | — | COM3 | 60 | ship 2026-12-13 11:46 |
| [LiquidWindows](shipping/profile_liquidwindows_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 45.036 | 68.270 | — | 🟢 0/947 (0.00%) | — | — | — | COM3 | 60 | ship 2026-12-13 11:48 |
| [DisplacementField](shipping/profile_displacementfield_teensy_2026-12-16.md) / [O3](O3/profile_displacementfield_teensy_2026-09-19.md) § ● | `df_timeline_step`<br>worst: noise, 44.144 ms / 16 fps | 🟢 44.144 (2) | 18.959 | 🟢 57.45 | 🟢 0/1919 (0.00%) | 🟢 0/1088 (0%) | +25,856 B | +22,144 B | COM3 | 121 | ship 2026-12-16 07:44<br>O3 2026-09-19 22:19 |
| [KaleidoscopeFlowers](shipping/profile_kaleidoscopeflowers_teensy_2026-12-13.md) / [O3](O3/profile_kaleidoscopeflowers_teensy_2026-08-26.md) § ● | `fx_shader_draw`<br>worst: fine-grid, 44.066 ms / 16 fps | 🟢 44.066 (3) | 64.986 | 🟢 33.38 (4) | 🟢 0/2755 (0.00%) | 🟢 0/4128 (0%) | +14,576 B | +11,712 B | COM4 | 173 | ship 2026-12-13 12:34<br>O3 2026-08-26 03:03 |
| [Galaxies](shipping/profile_galaxies_teensy_2026-12-16.md) ● | `gx_particle_step` | 🟢 43.903 | 1.419 | — | 🟢 0/949 (0.00%) | — | — | — | COM4 | 60 | ship 2026-12-16 12:22 |
| [KaleidoscopeSmooth](shipping/profile_kaleidoscopesmooth_teensy_2026-12-13.md) / [O3](O3/profile_kaleidoscopesmooth_architecture_teensy_2026-10-01.md) § ● | `fx_shader_draw`<br>worst: coupled-grid, 41.482 ms / 16 fps | 🟢 41.482 (4) | 65.251 | 🟢 30.314 (4) | 🟢 0/3825 (0.00%) | 🟢 0/4137 (0.00%) | +15,048 B | +8,624 B | COM4 | 240 | ship 2026-12-13 12:23<br>O3 2026-10-01 11:19 |
| [KaleidoscopeHexBright](shipping/profile_kaleidoscopehexbright_teensy_2026-12-13.md) / [O3](O3/profile_kaleidoscopehexbright_teensy_2026-08-26.md) § ● | `fx_shader_draw`<br>worst: hex-twin-wave, 41.383 ms / 16 fps | 🟢 41.383 (2) | 58.081 | 🟢 32.41 (3) | 🟢 0/1663 (0.00%) | 🟢 0/2368 (0%) | +14,520 B | +11,712 B | COM4 | 105 | ship 2026-12-13 12:26<br>O3 2026-08-26 03:14 |
| [GridWorms](shipping/profile_gridworms_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 38.127 | 53.211 | — | 🟢 0/945 (0.00%) | — | — | — | COM3 | 60 | ship 2026-12-13 11:27 |
| [AlienBrain](shipping/profile_alienbrain_teensy_2026-12-13.md) / [O3](O3/profile_alienbrain_teensy_2026-08-26.md) § ● | `fx_shader_draw`<br>worst: alien-brain-2 → alien-brain-3, 37.790 ms / 16 fps | 🟢 37.790 (4) | 58.280 | 🟢 27.90 (5) | 🟢 0/3826 (0.00%) | 🟢 0/4768 (0%) | +14,560 B | +11,712 B | COM3 | 240 | ship 2026-12-13 11:13<br>O3 2026-08-26 02:24 |
| [ForkFest](shipping/profile_forkfest_teensy_2026-12-16.md) ● | `ff_render` | 🟢 35.828 | 1.380 | — | 🟢 0/943 (0.00%) | — | — | — | COM3 | 60 | ship 2026-12-16 12:21 |
| [MobiusGrid](shipping/profile_mobiusgrid_teensy_2026-12-13.md) / [O3](O3/profile_mobiusgrid_teensy_2026-08-26.md) § ● | `fx_shader_draw`<br>worst: mobius-grid → mobius-grid-2, 33.112 ms / 16 fps | 🟢 33.112 (2) | 55.243 | 🟢 21.44 (3) | 🟢 0/1666 (0.00%) | 🟢 0/2688 (0%) | +13,448 B | +10,560 B | COM4 | 105 | ship 2026-12-13 11:44<br>O3 2026-08-26 01:30 |
| [GridSpace](shipping/profile_gridspace_teensy_2026-12-13.md) / [O3](O3/profile_gridspace_teensy_2026-08-26.md) ● | `fx_shader_draw` | 🟢 33.067 | 47.102 | 🟢 25.39 | 🟢 0/944 (0.00%) | 🟢 0/1088 (0%) | +14,424 B | +11,712 B | COM3 | 60 | ship 2026-12-13 11:25<br>O3 2026-08-26 02:33 |
| [HankinSolids](shipping/profile_hankinsolids_teensy_2026-12-16.md) / [O3](O3/profile_hankinsolids_teensy_2026-09-28.md) § ● | `hk_timeline_step`<br>worst: truncatedDodecahedron, 32.282 ms / 16 fps | 🟢 32.282 (18) | 19.801 | 🟢 32.865 (18) | 🟢 0/2703 (0.00%) | 🟢 0/4137 (0.00%) | +17,088 B | +2,144 B | COM4 | 170 | ship 2026-12-16 06:10<br>O3 2026-09-28 16:45 |
| [Comets](shipping/profile_comets_teensy_2026-12-16.md) / [O3](O3/profile_comets_teensy_2026-08-26.md) § ● | `cm_draw_trail`<br>worst: 5, 30.311 ms / 16 fps | 🟢 30.311 (12) | 0.862 | 🟢 28.71 (13) | 🟢 0/1903 (0.00%) | 🟢 0/4128 (0%) | +15,432 B | +12,944 B | COM4 | 120 | ship 2026-12-16 07:39<br>O3 2026-08-26 02:02 |
| [AlienOcean](shipping/profile_alienocean_teensy_2026-12-13.md) / [O3](O3/profile_alienocean_teensy_2026-08-26.md) ● | `fx_shader_draw` | 🟢 28.335 | 51.197 | 🟢 24.98 | 🟢 0/463 (0.00%) | 🟢 0/1088 (0%) | +13,648 B | +11,440 B | COM3 | 30 | ship 2026-12-13 11:16<br>O3 2026-08-26 02:28 |
| [GnomonicStars](shipping/profile_gnomonicstars_teensy_2026-12-16.md) / [O3](O3/profile_gnomonicstars_teensy_2026-08-26.md) ● | `gn_draw_stars` | 🟢 28.145 | 15.389 | 🟢 26.29 | 🟢 0/929 (0.00%) | 🟢 0/1088 (0%) | +12,184 B | +11,104 B | COM3 | 60 | ship 2026-12-16 07:46<br>O3 2026-08-26 01:22 |
| [Fishbowl](shipping/profile_fishbowl_teensy_2026-12-16.md) / [O3](O3/profile_fishbowl_teensy_2026-08-26.md) ● | `fish_build_vertices` | 🟢 27.490 | 1.622 | 🟢 21.29 | 🟢 0/941 (0.00%) | 🟢 0/1088 (0%) | +27,856 B | +26,400 B | COM3 | 60 | ship 2026-12-16 12:23<br>O3 2026-08-26 01:18 |
| [CosmicEyeball](shipping/profile_cosmiceyeball_teensy_2026-12-13.md) / [O3](O3/profile_cosmiceyeball_teensy_2026-08-26.md) ● | `fx_shader_draw` | 🟢 26.928 | 45.690 | 🟢 22.97 | 🟢 0/942 (0.00%) | 🟢 0/1088 (0%) | +12,552 B | +10,320 B | COM4 | 60 | ship 2026-12-13 12:36<br>O3 2026-08-26 03:05 |
| [AlienCore](shipping/profile_aliencore_teensy_2026-12-13.md) / [O3](O3/profile_aliencore_teensy_2026-08-26.md) ● | `fx_shader_draw` | 🟢 26.500 | 40.701 | 🟢 20.10 | 🟢 0/940 (0.00%) | 🟢 0/1088 (0%) | +13,648 B | +11,440 B | COM3 | 60 | ship 2026-12-13 11:20<br>O3 2026-08-26 02:30 |
| [PetalFlow](shipping/profile_petalflow_teensy_2026-12-13.md) / [O3](O3/profile_petalflow_teensy_2026-08-26.md) ● | `pf_draw_rings` | 🟢 25.823 | 20.375 | 🟢 10.77 | 🟢 0/459 (0.00%) | 🟢 0/1088 (0%) | +22,272 B | +21,008 B | COM4 | 30 | ship 2026-12-13 11:46<br>O3 2026-08-26 01:32 |
| [NeuralStorm](shipping/profile_neuralstorm_teensy_2026-12-16.md) § ● | `ns_trails`<br>Mycelium, 14.055 ms / 16 fps | 🟢 14.055 (4) | 9.653 | — | 🟢 0/1135 (0.00%) | — | — | — | COM3 | 72 | ship 2026-12-16 12:28 |
| [SphericalHarmonics](shipping/profile_sphericalharmonics_teensy_2026-12-13.md) / [O3](O3/profile_sphericalharmonics_teensy_2026-08-26.md) § ● | `sh_rasterize`<br>worst: mode 24 (l=4, m=4), 11.988 ms / 16 fps | 🟢 11.988 (24) | 19.914 | 🟢 11.70 (24) | 🟢 0/1535 (0.00%) | 🟢 0/3488 (0%) | +8,016 B | +6,400 B | COM4 | 96 | ship 2026-12-13 11:23<br>O3 2026-08-26 01:57 |

● The December 16 PointRoute refresh covers NeuralStorm, ForkFest, Fishbowl, HopfFibration, MindSplatter and Galaxies at `69cca8f80`. All 6,176 confirmed live draws met the 62.5 ms deadline. Neural Storm hold peaks ranged from 8.497 ms in Synapse to 14.055 ms in Mycelium.

● CurlFlow was captured on 2026-12-16 over its 60-second show slot.

● RiverStones was refreshed on 2026-12-14 (shipping) and 2026-12-15 (global O3).

● The December 16 review refresh covers ShapeShifter, IslamicStars, HankinSolids, Comets, DisplacementField and GnomonicStars. The remaining December 13 rows come from the two-board sweep. Knotwork uses its December 15 capture.

Shipping results use each configured show duration from the shipping firmware. The denominator counts frames confirmed complete by that elapsed-time boundary. Each report gives the possible additional boundary frames and their measured costs.
Setup frame 1 remains separate. Post-show capture padding is excluded from every
peak, spill denominator, phase readout and per-preset table.
A full cycle means the scheduled show slot; an additional wrap is not required.

§ Shipping cyclers carry one aligned line per preset colour bucket, red first;
(N) counts presets. Buckets include transitions and exclude setup frame 1.
Per-preset cost spans and hold-window selection are in the linked reports.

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

Current nine-preset shipping segment on COM4. The canonical
[report](shipping/profile_hyperlattice_teensy_2026-12-13.md#per-preset-table) gives the observed entry buckets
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

[GridSpace matched A/B](shipping/profile_gridspace_teensy_2026-10-17.md) preserves the historical same-source temporal-on/off measurements. Current shipping timing is in the canonical report above.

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
