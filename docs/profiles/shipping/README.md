# Shipping selective-O3 profiles

Ranked on-device results for the shipping `profile` image, covering the
47 effects in `targets/Phantasm/phantasm_playlist.def`. All 47 have canonical reports. Steady peak is worst-frame render within the scheduled show slot, excluding setup frame 1; setup render is listed separately. Steady spilled counts frames whose render exceeded
the 62.5 ms display window. Rows rank by spill fraction, then steady peak render.
🟢 zero spill; 🔴 any spill.

The earlier [bidirectional Filigree capture](profile_filigree_bidirectional_teensy_2026-11-20.md) includes both transition directions.

| Effect | Dominant scope | Peak steady ms | Setup frame 1 ms | Spilled | Board | Show s | Captured |
|---|---|--:|--:|--:|---|--:|---|
| [ShapeShifter](profile_shapeshifter_teensy_2026-12-16.md) § ● | `ss_draw_all`<br>worst: 8, 58.750 ms / 16 fps | 🟢 58.750 (9) | 80.798 | 🟢 0/4290 (0.00%) | COM4 | 269 | 2026-12-16 07:48 |
| [IslamicStars](profile_islamicstars_teensy_2026-12-16.md) § ● | `is_timeline_step`<br>worst: dodecahedron_hk35_ambo_hk62_ambo_relax_hk42, 57.753 ms / 16 fps | 🟢 57.753 (16) | 17.325 | 🟢 0/4879 (0.00%) | COM3 | 306 | 2026-12-16 07:42 |
| [RiverStones](profile_riverstones_teensy_2026-12-14.md) § ● | `fx_shader_draw`<br>river-stones → river-stones-2, 56.479 ms / 16 fps | 🟢 56.479 (2) | 68.503 | 🟢 0/1670 (0.00%) | COM3 | 105 | 2026-12-14 23:34 |
| [HyperLattice](profile_hyperlattice_teensy_2026-12-13.md) § ● | `hl_shader_draw`<br>worst: octet-4d-flight, 56.299 ms / 16 fps | 🟢 56.299 (9) | 46.475 | 🟢 0/5423 (0.00%) | COM3 | 340 | 2026-12-13 11:37 |
| [MeshFeedback](profile_meshfeedback_teensy_2026-12-13.md) § ● | `mf_feedback_flush`<br>worst: WigglingWormhole, 56.122 ms / 16 fps | 🟢 56.122 (12) | 31.967 | 🟢 0/2887 (0.00%) | COM4 | 181 | 2026-12-13 11:30 |
| [AshCloud](profile_ashcloud_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 55.015 | 84.513 | 🟢 0/950 (0.00%) | COM3 | 60 | 2026-12-13 11:43 |
| [JewelMelt](profile_jewelmelt_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 54.139 | 83.514 | 🟢 0/949 (0.00%) | COM4 | 60 | 2026-12-13 12:38 |
| [Raymarch](profile_raymarch_teensy_2026-12-13.md) ● | `rm_shader_draw` | 🟢 53.974 | 97.132 | 🟢 0/470 (0.00%) | COM4 | 30 | 2026-12-13 11:47 |
| [Millefiori](profile_millefiori_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 53.196 | 83.050 | 🟢 0/950 (0.00%) | COM3 | 60 | 2026-12-13 11:30 |
| [RingSpin](profile_ringspin_teensy_2026-12-13.md) ● | `rs_draw_rings` | 🟢 52.066 | 3.324 | 🟢 0/948 (0.00%) | COM4 | 60 | 2026-12-13 11:49 |
| [BZReactionDiffusion](profile_bzreactiondiffusion_teensy_2026-12-13.md) ● | `bz_render` | 🟢 51.873 | 90.616 | 🟢 0/950 (0.00%) | COM3 | 60 | 2026-12-13 12:18 |
| [HopfFibration](profile_hopffibration_teensy_2026-12-16.md) ● | `hf_render_trails` | 🟢 51.487 | 0.691 | 🟢 0/945 (0.00%) | COM4 | 60 | 2026-12-16 12:17 |
| [KaleidoscopeMelt](profile_kaleidoscopemelt_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 51.291 | 81.196 | 🟢 0/950 (0.00%) | COM4 | 60 | 2026-12-13 12:39 |
| [DreamBalls](profile_dreamballs_teensy_2026-12-13.md) § ● | `db_timeline_step`<br>worst: 9, 50.738 ms / 16 fps | 🟢 50.738 (10) | 48.002 | 🟢 0/3188 (0.00%) | COM4 | 200 | 2026-12-13 11:40 |
| [GridWarp](profile_gridwarp_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 50.190 | 77.839 | 🟢 0/949 (0.00%) | COM3 | 60 | 2026-12-13 11:52 |
| [Filigree](profile_filigree_teensy_2026-12-13.md) § ● | `fx_shader_draw`<br>worst: ember-lattice → jade-weave, 50.127 ms / 16 fps | 🟢 50.127 (2) | 56.460 | 🟢 0/1665 (0.00%) | COM3 | 105 | 2026-12-13 12:10 |
| [CurlFlow](profile_curlflow_teensy_2026-12-16.md) ● | `fx_shader_draw` | 🟢 49.764 | 83.061 | 🟢 0/949 (0.00%) | COM3 | 60 | 2026-12-16 00:40 |
| [KaleidoscopeHexOil](profile_kaleidoscopehexoil_teensy_2026-12-13.md) § ● | `fx_shader_draw`<br>worst: kaleidoscope-hex-oil-2, 48.834 ms / 16 fps | 🟢 48.834 (2) | 73.060 | 🟢 0/1668 (0.00%) | COM4 | 105 | 2026-12-13 12:18 |
| [GSReactionDiffusion](profile_gsreactiondiffusion_teensy_2026-12-13.md) ● | `grd_render` | 🟢 47.409 | 24.664 | 🟢 0/945 (0.00%) | COM3 | 60 | 2026-12-13 12:27 |
| [MindSplatter](profile_mindsplatter_teensy_2026-12-16.md) § ● | `msp_draw_particles`<br>Preset 7, 47.330 ms / 16 fps | 🟢 47.330 (8) | 0.631 | 🟢 0/1263 (0.00%) | COM4 | 80 | 2026-12-16 12:20 |
| [KaleidoscopeMandala](profile_kaleidoscopemandala_teensy_2026-12-13.md) § ● | `fx_shader_draw`<br>worst: wave-mirror → cup-hue, 47.014 ms / 16 fps | 🟢 47.014 (2) | 67.390 | 🟢 0/1663 (0.00%) | COM3 | 105 | 2026-12-13 11:23 |
| [MermaidSkin](profile_mermaidskin_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 46.506 | 69.025 | 🟢 0/948 (0.00%) | COM3 | 60 | 2026-12-13 11:41 |
| [ChromaticLichen](profile_chromaticlichen_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 46.013 | 67.935 | 🟢 0/948 (0.00%) | COM3 | 60 | 2026-12-13 11:39 |
| [Knotwork](profile_knotwork_teensy_2026-12-15.md) § ● | `fx_shader_draw`<br>worst: `dodeca-gothic` (3), 45.401 ms / 16 fps | 🟢 45.401 (6) | 78.271 | 🟢 0/2143 (0.00%) | COM3 | 135 | 2026-12-15 07:54 |
| [Iridescence](profile_iridescence_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 45.354 | 83.232 | 🟢 0/949 (0.00%) | COM3 | 60 | 2026-12-13 11:57 |
| [Involution](profile_involution_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 45.107 | 81.591 | 🟢 0/949 (0.00%) | COM3 | 60 | 2026-12-13 11:46 |
| [LiquidWindows](profile_liquidwindows_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 45.036 | 68.270 | 🟢 0/947 (0.00%) | COM3 | 60 | 2026-12-13 11:48 |
| [DisplacementField](profile_displacementfield_teensy_2026-12-16.md) § ● | `df_timeline_step`<br>worst: noise, 44.144 ms / 16 fps | 🟢 44.144 (2) | 18.959 | 🟢 0/1919 (0.00%) | COM3 | 121 | 2026-12-16 07:44 |
| [KaleidoscopeFlowers](profile_kaleidoscopeflowers_teensy_2026-12-13.md) § ● | `fx_shader_draw`<br>worst: fine-grid, 44.066 ms / 16 fps | 🟢 44.066 (3) | 64.986 | 🟢 0/2755 (0.00%) | COM4 | 173 | 2026-12-13 12:34 |
| [Galaxies](profile_galaxies_teensy_2026-12-16.md) ● | `gx_particle_step` | 🟢 43.903 | 1.419 | 🟢 0/949 (0.00%) | COM4 | 60 | 2026-12-16 12:22 |
| [KaleidoscopeSmooth](profile_kaleidoscopesmooth_teensy_2026-12-13.md) § ● | `fx_shader_draw`<br>worst: coupled-grid, 41.482 ms / 16 fps | 🟢 41.482 (4) | 65.251 | 🟢 0/3825 (0.00%) | COM4 | 240 | 2026-12-13 12:23 |
| [KaleidoscopeHexBright](profile_kaleidoscopehexbright_teensy_2026-12-13.md) § ● | `fx_shader_draw`<br>worst: hex-twin-wave, 41.383 ms / 16 fps | 🟢 41.383 (2) | 58.081 | 🟢 0/1663 (0.00%) | COM4 | 105 | 2026-12-13 12:26 |
| [GridWorms](profile_gridworms_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 38.127 | 53.211 | 🟢 0/945 (0.00%) | COM3 | 60 | 2026-12-13 11:27 |
| [AlienBrain](profile_alienbrain_teensy_2026-12-13.md) § ● | `fx_shader_draw`<br>worst: alien-brain-2 → alien-brain-3, 37.790 ms / 16 fps | 🟢 37.790 (4) | 58.280 | 🟢 0/3826 (0.00%) | COM3 | 240 | 2026-12-13 11:13 |
| [ForkFest](profile_forkfest_teensy_2026-12-16.md) ● | `ff_render` | 🟢 35.828 | 1.380 | 🟢 0/943 (0.00%) | COM3 | 60 | 2026-12-16 12:21 |
| [MobiusGrid](profile_mobiusgrid_teensy_2026-12-13.md) § ● | `fx_shader_draw`<br>worst: mobius-grid → mobius-grid-2, 33.112 ms / 16 fps | 🟢 33.112 (2) | 55.243 | 🟢 0/1666 (0.00%) | COM4 | 105 | 2026-12-13 11:44 |
| [GridSpace](profile_gridspace_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 33.067 | 47.102 | 🟢 0/944 (0.00%) | COM3 | 60 | 2026-12-13 11:25 |
| [HankinSolids](profile_hankinsolids_teensy_2026-12-16.md) § ● | `hk_timeline_step`<br>worst: truncatedDodecahedron, 32.282 ms / 16 fps | 🟢 32.282 (18) | 19.801 | 🟢 0/2703 (0.00%) | COM4 | 170 | 2026-12-16 06:10 |
| [Comets](profile_comets_teensy_2026-12-16.md) § ● | `cm_draw_trail`<br>worst: 5, 30.311 ms / 16 fps | 🟢 30.311 (12) | 0.862 | 🟢 0/1903 (0.00%) | COM4 | 120 | 2026-12-16 07:39 |
| [AlienOcean](profile_alienocean_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 28.335 | 51.197 | 🟢 0/463 (0.00%) | COM3 | 30 | 2026-12-13 11:16 |
| [GnomonicStars](profile_gnomonicstars_teensy_2026-12-16.md) ● | `gn_draw_stars` | 🟢 28.145 | 15.389 | 🟢 0/929 (0.00%) | COM3 | 60 | 2026-12-16 07:46 |
| [Fishbowl](profile_fishbowl_teensy_2026-12-16.md) ● | `fish_build_vertices` | 🟢 27.490 | 1.622 | 🟢 0/941 (0.00%) | COM3 | 60 | 2026-12-16 12:23 |
| [CosmicEyeball](profile_cosmiceyeball_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 26.928 | 45.690 | 🟢 0/942 (0.00%) | COM4 | 60 | 2026-12-13 12:36 |
| [AlienCore](profile_aliencore_teensy_2026-12-13.md) ● | `fx_shader_draw` | 🟢 26.500 | 40.701 | 🟢 0/940 (0.00%) | COM3 | 60 | 2026-12-13 11:20 |
| [PetalFlow](profile_petalflow_teensy_2026-12-13.md) ● | `pf_draw_rings` | 🟢 25.823 | 20.375 | 🟢 0/459 (0.00%) | COM4 | 30 | 2026-12-13 11:46 |
| [NeuralStorm](profile_neuralstorm_teensy_2026-12-16.md) § ● | `ns_trails`<br>Mycelium, 14.055 ms / 16 fps | 🟢 14.055 (4) | 9.653 | 🟢 0/1135 (0.00%) | COM3 | 72 | 2026-12-16 12:28 |
| [SphericalHarmonics](profile_sphericalharmonics_teensy_2026-12-13.md) § ● | `sh_rasterize`<br>worst: mode 24 (l=4, m=4), 11.988 ms / 16 fps | 🟢 11.988 (24) | 19.914 | 🟢 0/1535 (0.00%) | COM4 | 96 | 2026-12-13 11:23 |

● The December 16 PointRoute refresh covers NeuralStorm, ForkFest, Fishbowl, HopfFibration, MindSplatter and Galaxies at `69cca8f80`. All 6,176 confirmed live draws met the 62.5 ms deadline. Neural Storm hold peaks ranged from 8.497 ms in Synapse to 14.055 ms in Mycelium.

● CurlFlow was captured on 2026-12-16 over its 60-second show slot.

● RiverStones was refreshed on 2026-12-14.

● The December 16 review refresh covers ShapeShifter, IslamicStars, HankinSolids, Comets, DisplacementField and GnomonicStars. The remaining December 13 rows come from the two-board sweep. Knotwork uses its December 15 capture.

Shipping results use each configured show duration from the shipping firmware. The denominator counts frames confirmed complete by that elapsed-time boundary. Each report gives the possible additional boundary frames and their measured costs.
Setup frame 1 remains separate. Post-show capture padding is excluded from every
peak, spill denominator, phase readout and per-preset table.
A full cycle means the scheduled show slot; an additional wrap is not required.

§ Shipping cyclers carry one aligned line per preset colour bucket, red first;
(N) counts presets. Buckets include transitions and exclude setup frame 1.
Per-preset cost spans and hold-window selection are in the linked reports.

## Supplemental experimental presets

Historical fixed opt-in captures; these do not change the normal firmware
roster ranking. Triangular has since been removed.

| Preset | Dominant scope | Peak render ms | Spilled | Captured |
| --- | --- | ---: | ---: | --- |
| HyperLattice Triangular (supporting artifact removed) | `hl_shader_draw` | 🔴 134.620 | 🔴 441/441 (100%) | 2026-09-27 21:59 |
| HyperLattice Octet 3D (supporting artifact removed) | `hl_shader_draw` | 🔴 96.869 | 🔴 548/548 (100%) | 2026-09-27 22:50 |

See the main index's [historical fixed-preset notes](../README.md#historical-fixed-preset-captures), including the separate Cubic Wide Flight shipping check.

## Octet optimization supplement

[2026-09-27 Octet snapshot](profile_hyperlattice_octet_teensy_2026-09-27.md).

| Preset | Peak ms | Spilled | Captured |
|---|---:|---:|---|
| [Octet 4D (index 3 at capture time)](profile_hyperlattice_octet4d_teensy_2026-09-28.md) | 🔴 143.318 | 🔴 233/233 (100.00%) | 2026-09-28 09:53 |
| [Octet 3D (index 2 at capture time)](profile_hyperlattice_octet_preset3_teensy_2026-09-28.md) | 🟢 45.688 | 🟢 0/1096 (0.00%) | 2026-09-28 09:56 |
| [Octet wide (index 4 at capture time)](profile_hyperlattice_octet_preset5_teensy_2026-09-28.md) | 🟢 45.242 | 🟢 0/1096 (0.00%) | 2026-09-28 09:53 |

Updated 2026-09-28 09:53–09:56 after the Octet 58 ms Tiers 1–2 (`1bb522211`). Opt-in held presets, startup excluded; 4D on COM3, 3D on COM4. Earlier optimization and 4D evidence (supporting artifact removed).

## Shell flight supplement

Sphere-only renderer; two authored fixed presets on COM4, startup excluded. [Paired surface report](profile_hyperlattice_shell_flight_teensy_2026-09-29.md).

| Preset | Peak render ms | Spilled/live frames | Captured local |
|---|--:|--:|---|
| Shell Flight (index 5 at capture time) | 🔴 123.553 | 🔴 228/228 (100.00%) | 2026-09-29 08:03 |
| Shell Close Flight (index 6 at capture time) | 🔴 125.186 | 🔴 228/228 (100.00%) | 2026-09-29 08:06 |

## Earlier captures

[Knotwork five-preset capture](profile_knotwork_five_presets_teensy_2026-12-11.md).

Preserved architecture snapshots, superseded in the ranking by the current canonical captures.

- [MindSplatter 2026-10-01](profile_mindsplatter_architecture_teensy_2026-10-01.md).
- [HyperLattice 2026-10-01](profile_hyperlattice_architecture_teensy_2026-10-01.md).
- [ChromaticLichen 2026-10-01](profile_chromaticlichen_architecture_teensy_2026-10-01.md).
- [KaleidoscopeSmooth 2026-10-01](profile_kaleidoscopesmooth_architecture_teensy_2026-10-01.md).

Experimental clock characterization: [GnomonicStars bounded-channel comparison](profile_gnomonicstars_clock_experiment_teensy_2026-10-07.md). Historical paired measurements; the current canonical report measures the shipping bounded channel phases.

Integer direct-AA validation: [ShapeShifter paired capture](profile_shapeshifter_integer_aa_teensy_2026-10-10.md). Historical paired measurements at their recorded source snapshots.

## Temporal sampling comparison

[GridSpace matched A/B](profile_gridspace_teensy_2026-10-17.md) preserves the historical same-source temporal-on/off measurements. Current shipping timing is in the canonical report above.

## Palette-pattern recipe qualification

[GridSpace recipe overrides, 2026-10-29](profile_gridspace_palette_patterns_teensy_2026-10-29.md) qualify selected source, mechanic and evaluation combinations separately from the normal GridSpace shipping row.
