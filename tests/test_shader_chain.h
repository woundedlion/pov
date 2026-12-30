/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file test_shader_chain.h
 * @brief Chain status wire names and test registration. */

#include "tests/shader_chain_fixture.h"
#include "tests/shader_chain/default_chain_mirror.h"
#include "tests/shader_chain/lifecycle.h"
#include "tests/shader_chain/program_cases.h"
#include "tests/shader_chain/lifecycle_cases.h"
#include "tests/shader_chain/sphere_ops.h"
#include "tests/shader_chain/lens_displacement.h"
#include "tests/shader_chain/tangent_cases.h"
#include "tests/shader_chain/warp_ops.h"
#include "tests/shader_chain/projection_ops.h"
#include "tests/shader_chain/field_ops.h"
#include "tests/shader_chain/sample_ops.h"
#include "tests/shader_chain/spherical_sources.h"
#include "tests/shader_chain/knotwork_geometry.h"
#include "tests/shader_chain/knotwork_grid.h"
#include "tests/shader_chain/knotwork_half_width.h"
#include "tests/shader_chain/truchet_geometry.h"
#include "tests/shader_chain/palette_ops.h"
#include "tests/shader_chain/effect_cases.h"
#include "tests/shader_chain/parameter_ranges.h"
#include "tests/shader_chain/modulation_cases.h"
#include "tests/shader_chain/snapshot_cases.h"

namespace hs_test {
namespace shader_chain_tests {

// Admission-rule constants mirrored by scripts/shader_workbench.mjs.

static_assert(PB::Warp::CURL_VECTOR_COMPONENT_MAX == 4.0f);
static_assert(In::Op::curl_intervals(In::Op::CurlIntegrator::EULER1) == 1);
static_assert(In::Op::curl_intervals(In::Op::CurlIntegrator::MIDPOINT2) == 2);
static_assert(In::Op::curl_intervals(In::Op::CurlIntegrator::MIDPOINT4) == 4);

/// @param status Interpreter status.
/// @return Wire spelling expected by the JavaScript client.
inline const char *expected_chain_status_name(In::ChainStatus status) {
  switch (status) {
  case In::ChainStatus::OK:
    return "OK";
  case In::ChainStatus::NOT_CHAIN_EFFECT:
    return "NOT_CHAIN_EFFECT";
  case In::ChainStatus::MALFORMED_PAYLOAD:
    return "MALFORMED_PAYLOAD";
  case In::ChainStatus::EMPTY:
    return "EMPTY";
  case In::ChainStatus::TOO_LONG:
    return "TOO_LONG";
  case In::ChainStatus::UNKNOWN_OPERATOR:
    return "UNKNOWN_OPERATOR";
  case In::ChainStatus::DUPLICATE_INSTANCE:
    return "DUPLICATE_INSTANCE";
  case In::ChainStatus::MALFORMED_INSTANCE:
    return "MALFORMED_INSTANCE";
  case In::ChainStatus::ENTRY_FAMILY:
    return "ENTRY_FAMILY";
  case In::ChainStatus::EXIT_FAMILY:
    return "EXIT_FAMILY";
  case In::ChainStatus::CARRIER_MISMATCH:
    return "CARRIER_MISMATCH";
  case In::ChainStatus::FRAGMENT_MISMATCH:
    return "FRAGMENT_MISMATCH";
  case In::ChainStatus::ARENA_OVERFLOW:
    return "ARENA_OVERFLOW";
  case In::ChainStatus::PARAM_OVERFLOW:
    return "PARAM_OVERFLOW";
  case In::ChainStatus::MIGRATE_FAILED:
    return "MIGRATE_FAILED";
  }
  return nullptr;
}

/** @brief Every status byte maps to the pinned label or UNKNOWN. */
inline void test_shader_chain_status_names() {
  for (unsigned raw = 0; raw <= UINT8_MAX; ++raw) {
    const auto status = static_cast<In::ChainStatus>(raw);
    const char *const expected = expected_chain_status_name(status);
    HS_EXPECT_STREQ(In::chain_status_name(status),
                    expected ? expected : "UNKNOWN");
  }
}

inline int run_shader_chain_tests() {
  ModuleFixture fixture("shader_chain");
  HS_RUN(test_shader_chain_table_integrity);
  HS_RUN(test_shader_chain_state_restore_values);
  HS_RUN(test_shader_chain_table_behavior);
  HS_RUN(test_shader_chain_schema_invariants);
  HS_RUN(test_shader_chain_schema_shared_fields);
  HS_RUN(test_shader_chain_schema_defaults_match_params);
  HS_RUN(test_shader_chain_instance_id_wellformed);
  HS_RUN(test_shader_chain_slot_and_hash_contract);
  HS_RUN(test_shader_chain_catalog_ids_versioned_and_unique);
  HS_RUN(test_shader_chain_catalog_defaults_within_domain);
  HS_RUN(test_shader_chain_catalog_blocks_match_layouts);
  HS_RUN(test_shader_chain_catalog_fits_arena);
  HS_RUN(test_shader_chain_catalog_matches_wasm_outside_blocks);
  HS_RUN(test_shader_chain_default_chain_renders);
  HS_RUN(test_shader_chain_param_address_channel);
  HS_RUN(test_shader_chain_parity_rotate_project);
  HS_RUN(test_shader_chain_parameter_ranges);
  HS_RUN(test_shader_chain_axis_ranges);
  HS_RUN(test_shader_chain_harmonic_ranges);
  HS_RUN(test_tangent_integer_gates);
  HS_RUN(test_tangent_integer_controls);
  HS_RUN(test_symmetric_sectoral_phase);
  HS_RUN(test_symmetric_single_strength);
  HS_RUN(test_symmetric_gain_equivalence);
  HS_RUN(test_symmetric_frame_rotation);
  HS_RUN(test_symmetric_rotation_clock);
  HS_RUN(test_symmetric_snapshot_clock);
  HS_RUN(test_tangent_step_integrators);
  HS_RUN(test_tangent_antipodal_midpoint);
  HS_RUN(test_tangent_operator_admission);
  HS_RUN(test_tangent_periodic_samples_are_admissible);
  HS_RUN(test_tangent_admitted_domain);
  HS_RUN(test_tangent_orientation_polar_continuity);
  HS_RUN(test_tangent_mixed_boundaries);
  HS_RUN(test_tangent_phase_clock);
  HS_RUN(test_potential_invariant_drift_clock);
  HS_RUN(test_tangent_dynamic_advisory);
  HS_RUN(test_shader_chain_parity_displace_curl);
  HS_RUN(test_shader_chain_parity_displace_direct);
  HS_RUN(test_shader_chain_parity_displace_ripple);
  HS_RUN(test_shader_chain_ripple_bursts);
  HS_RUN(test_shader_chain_twist_animation);
  HS_RUN(test_shader_chain_twist_axis_short_arc);
  HS_RUN(test_shader_chain_parity_lens_ops);
  HS_RUN(test_shader_chain_twist_closed_form);
  HS_RUN(test_shader_chain_lens_controls);
  HS_RUN(test_lens_displacement_metric);
  HS_RUN(test_twist_displacement_paths);
  HS_RUN(test_mobius_displacement_paths);
  HS_RUN(test_fold_displacement_invariance);
  HS_RUN(test_lens_displacement_composition);
  HS_RUN(test_lens_displacement_modulation);
  HS_RUN(test_lens_displacement_metadata);
  HS_RUN(test_shader_chain_parity_project_ops);
  HS_RUN(test_shader_chain_atlas_full_face_edge_fade);
  HS_RUN(test_shader_chain_peirce_square_dispatch);
  HS_RUN(test_shader_chain_projection_frame_policy);
  HS_RUN(test_shader_chain_parity_project_hemispheres);
  HS_RUN(test_shader_chain_parity_field_ops);
  HS_RUN(test_shader_chain_fragment_coordinate);
  HS_RUN(test_shader_chain_fragment_conventions);
  HS_RUN(test_shader_chain_strand_layers);
  HS_RUN(test_shader_chain_probability_response);
  HS_RUN(test_shader_chain_probability_mask);
  HS_RUN(test_shader_chain_transfer_underlay);
  HS_RUN(test_shader_chain_cutout_underlay);
  HS_RUN(test_shader_chain_uniform_coverage);
  HS_RUN(test_shader_chain_probability_underlay);
  HS_RUN(test_shader_chain_parity_warp_affine_mirror);
  HS_RUN(test_shader_chain_affine_lattice_wrap);
  HS_RUN(test_shader_chain_affine_lattice_distance);
  HS_RUN(test_shader_chain_affine_fallback_period);
  HS_RUN(test_shader_chain_affine_hex_lattice);
  HS_RUN(test_shader_chain_affine_repeat_reduction);
  HS_RUN(test_shader_chain_affine_repeat_cells);
  HS_RUN(test_shader_chain_affine_interval);
  HS_RUN(test_shader_chain_affine_reads_source_lattice);
  HS_RUN(test_shader_chain_affine_column_lattice);
  HS_RUN(test_shader_chain_wave_shear_phase_period);
  HS_RUN(test_shader_chain_parity_warp_wave_shear);
  HS_RUN(test_shader_chain_parity_warp_vortex);
  HS_RUN(test_shader_chain_parity_warp_vector_noise);
  HS_RUN(test_shader_chain_noise_instances_decorrelate);
  HS_RUN(test_shader_chain_parity_warp_polar_chart);
  HS_RUN(test_shader_chain_parity_warp_curl_flow);
  HS_RUN(test_shader_chain_parity_sample_variants);
  HS_RUN(test_shader_chain_parity_sample_twin_wave);
  HS_RUN(test_shader_chain_parity_sample_bands);
  HS_RUN(test_shader_chain_bands_column_angle);
  HS_RUN(test_shader_chain_bands_latitudes);
  HS_RUN(test_shader_chain_parity_sample_spiral);
  HS_RUN(test_shader_chain_spiral_spherical_center);
  HS_RUN(test_shader_chain_spiral_south_pole);
  HS_RUN(test_shader_chain_spiral_longitude_wrap);
  HS_RUN(test_shader_chain_grid_lattice_symmetry);
  HS_RUN(test_shader_chain_grid_motion_equivalence);
  HS_RUN(test_shader_chain_spiral_rotation_equivalence);
  HS_RUN(test_shader_chain_spiral_zero_arms_rings);
  HS_RUN(test_shader_chain_parity_sample_tessellation);
  HS_RUN(test_shader_chain_large_finite_path_length);
  HS_RUN(test_shader_chain_composed_noise_domain);
  HS_RUN(test_shader_chain_noise_operator_domain);
  HS_RUN(test_shader_chain_turn_clock_reduction);
  HS_RUN(test_shader_chain_parity_sample_projected_noise);
  HS_RUN(test_shader_chain_planar_matches_single_kind_sources);
  HS_RUN(test_shader_chain_planar_column_weights_and_fields);
  HS_RUN(test_shader_chain_same_kind_endpoint_fields);
  HS_RUN(test_shader_chain_affine_morph_phase_wrap);
  HS_RUN(test_shader_chain_planar_morph_across_lattices);
  HS_RUN(test_shader_chain_planar_morph_across_lattices_through_warp);
  HS_RUN(test_shader_chain_planar_morph_across_lattices_through_affine);
  HS_RUN(test_shader_chain_planar_preview_writes_and_clock_migration);
  HS_RUN(test_shader_chain_planar_clock_migration_routes);
  HS_RUN(test_shader_chain_spherical_noise_policy);
  HS_RUN(test_shader_chain_spherical_cells_policy);
  HS_RUN(test_shader_chain_spherical_fragments);
  HS_RUN(test_shader_chain_spherical_lissajous);
  HS_RUN(test_shader_chain_lissajous_crossing_weave);
  HS_RUN(test_shader_chain_lissajous_crossing_shadow);
  HS_RUN(test_shader_chain_lissajous_even_winding);
  HS_RUN(test_shader_chain_lissajous_arc_length);
  HS_RUN(test_shader_chain_lissajous_subsample_coverage);
  HS_RUN(test_shader_chain_lissajous_polar_coverage);
  HS_RUN(test_shader_chain_spherical_tiling_edges);
  HS_RUN(test_shader_chain_spherical_tiling_faces);
  HS_RUN(test_shader_chain_spherical_tiling_registry);
  HS_RUN(test_shader_chain_spherical_tiling_mixed_seams);
  HS_RUN(test_shader_chain_spherical_tiling_morph);
  HS_RUN(test_shader_chain_spherical_snapshot_refusals);
  HS_RUN(test_shader_chain_tiling_edge_store_admission);
  HS_RUN(test_shader_chain_tiling_compact_store_admission);
  HS_RUN(test_shader_chain_tiling_compact_store_builds_every_solid);
  HS_RUN(test_shader_chain_tiling_derived_records_match_stored);
  HS_RUN(test_shader_chain_tiling_edge_store_builds_admitted);
  HS_RUN(test_shader_chain_tiling_thickness_crossing_keeps_geometry);
  HS_RUN(test_shader_chain_tiling_indices_match_exhaustive_scan);
  HS_RUN(test_shader_chain_tiling_tables_match_exhaustive_scan);
  HS_RUN(test_shader_chain_spherical_source_pipeline);
  HS_RUN(test_shader_chain_spherical_noise_lifecycle);
  HS_RUN(test_shader_chain_equiangular_cube_grid);
  HS_RUN(test_shader_chain_spherical_truchet_policy);
  HS_RUN(test_shader_chain_spherical_truchet_edges);
  HS_RUN(test_shader_chain_spherical_truchet_profile);
  HS_RUN(test_shader_chain_spherical_truchet_crossing);
  HS_RUN(test_shader_chain_ribbon_trim_continuity);
  HS_RUN(test_shader_chain_spherical_truchet_border);
  HS_RUN(test_shader_chain_spherical_truchet_solids);
  HS_RUN(test_shader_chain_truchet_ribbon_registers);
  HS_RUN(test_shader_chain_spherical_truchet_symmetry);
  HS_RUN(test_shader_chain_spherical_truchet_seed_symmetry);
  HS_RUN(test_shader_chain_spherical_knotwork_policy);
  HS_RUN(test_shader_chain_spherical_knotwork_solids);
  HS_RUN(test_shader_chain_spherical_knotwork_tables);
  HS_RUN(test_shader_chain_spherical_knotwork_weave);
  HS_RUN(test_shader_chain_spherical_knotwork_ports);
  HS_RUN(test_shader_chain_spherical_knotwork_variants);
  HS_RUN(test_shader_chain_knotwork_port_coverage);
  HS_RUN(test_shader_chain_knotwork_curve_turns);
  HS_RUN(test_shader_chain_knotwork_cube_leaf_seam);
  HS_RUN(test_shader_chain_knotwork_lobed_turns);
  HS_RUN(test_shader_chain_knotwork_lotus_midpoints);
  HS_RUN(test_shader_chain_knotwork_route_endpoint_phases);
  HS_RUN(test_shader_chain_knotwork_arc_metrics);
  HS_RUN(test_shader_chain_knotwork_metric_cache_reuse);
  HS_RUN(test_shader_chain_knotwork_ornament_ids);
  HS_RUN(test_shader_chain_knotwork_trefoil_containment);
  HS_RUN(test_shader_chain_knotwork_solid_reset);
  HS_RUN(test_shader_chain_knotwork_face_cells);
  HS_RUN(test_shader_chain_knotwork_cell_glow_scale);
  HS_RUN(test_shader_chain_knotwork_return_seams);
  HS_RUN(test_shader_chain_knotwork_vertex_shadow_seams);
  HS_RUN(test_shader_chain_knotwork_cell_glow_corner);
  HS_RUN(test_shader_chain_knotwork_weave_cache_clock_wrap);
  HS_RUN(test_shader_chain_knotwork_grid_matches_scan);
  HS_RUN(test_shader_chain_knotwork_plain_scan_metrics);
  HS_RUN(test_shader_chain_knotwork_fold_layers);
  HS_RUN(test_shader_chain_knotwork_fold_cap);
  HS_RUN(test_shader_chain_knotwork_folded_exit_join);
  HS_RUN(test_shader_chain_knotwork_ring_crossings);
  HS_RUN(test_shader_chain_knotwork_medallion_cull);
  HS_RUN(test_shader_chain_knotwork_icosahedron_loop);
  HS_RUN(test_shader_chain_knotwork_vertex_crossings);
  HS_RUN(test_shader_chain_knotwork_catalog_motif_sweep);
  HS_RUN(test_shader_chain_spherical_knotwork_crossings_alternate);
  HS_RUN(test_shader_chain_knotwork_routed_ids);
  HS_RUN(test_shader_chain_knotwork_identity_counts);
  HS_RUN(test_shader_chain_knotwork_ring_classes);
  HS_RUN(test_shader_chain_knotwork_strand_id_seam);
  HS_RUN(test_shader_chain_knotwork_id_cache_solid_key);
  HS_RUN(test_shader_chain_knotwork_join_limit_matches_full_reach);
  HS_RUN(test_shader_chain_knotwork_store_retains_live_tables);
  HS_RUN(test_shader_chain_knotwork_grid_capacity);
  HS_RUN(test_shader_chain_knotwork_equal_height_ring_layers);
  HS_RUN(test_shader_chain_knotwork_overlapping_strands_blend_rgb);
  HS_RUN(test_shader_chain_knotwork_crossing_core_order);
  HS_RUN(test_shader_chain_knotwork_parallel_strands_cast_no_shadow);
  HS_RUN(test_shader_chain_knotwork_polyline_vertex_crossings_alternate);
  HS_RUN(test_shader_chain_knotwork_nested_return_separation);
  HS_RUN(test_shader_chain_knotwork_multistrand_overlap);
  HS_RUN(test_shader_chain_knotwork_catalan_ports);
  HS_RUN(test_shader_chain_knotwork_solid_scale);
  HS_RUN(test_shader_chain_knotwork_strand_half_width);
  HS_RUN(test_shader_chain_knotwork_ringed_star_half_width);
  HS_RUN(test_shader_chain_knotwork_center_half_width);
  HS_RUN(test_shader_chain_knotwork_vertex_loop_half_width);
  HS_RUN(test_shader_chain_knotwork_vertex_loop_seam);
  HS_RUN(test_shader_chain_knotwork_grid_parity);
  HS_RUN(test_shader_chain_knotwork_mixed_face_seams);
  HS_RUN(test_shader_chain_knotwork_preset_seams);
  HS_RUN(test_shader_chain_knotwork_preset_interiors);
  HS_RUN(test_shader_chain_knotwork_middle_weight);
  HS_RUN(test_shader_chain_knotwork_layer_overflow);
  HS_RUN(test_shader_chain_knotwork_unlit_caster_shadow);
  HS_RUN(test_ribbon_profile_scale_bound);
  HS_RUN(test_truchet_random_weave);
  HS_RUN(test_truchet_shadow_border);
  HS_RUN(test_spherical_truchet_region_seams);
  HS_RUN(test_shader_chain_truchet_weave_across_quad_edges);
  HS_RUN(test_shader_chain_cubed_sphere_projection);
  HS_RUN(test_shader_chain_parity_colorize_variants);
  HS_RUN(test_shader_chain_palette_selection);
  HS_RUN(test_shader_chain_cycling_palette_morph);
  HS_RUN(test_shader_chain_palette_cycle_speed);
  HS_RUN(test_shader_chain_frozen_palette);
  HS_RUN(test_shader_chain_journey);
  HS_RUN(test_shader_chain_palette_phase_motion);
  HS_RUN(test_shader_chain_palette_gap_modes);
  HS_RUN(test_shader_chain_palette_gap_layers);
  HS_RUN(test_shader_chain_palette_equal_height_opacity);
  HS_RUN(test_shader_chain_palette_gap_knotwork);
  HS_RUN(test_shader_chain_palette_gap_restore);
  HS_RUN(test_shader_chain_palette_gap_modulation);
  HS_RUN(test_shader_chain_palette_preset_morph);
  HS_RUN(test_shader_chain_authored_palette_history);
  HS_RUN(test_shader_chain_combined_color_modulation);
  HS_RUN(test_shader_chain_combined_color_admission);
  HS_RUN(test_shader_chain_refusal_shape);
  HS_RUN(test_shader_chain_refusal_budget_overflows);
  HS_RUN(test_shader_chain_program_lifetime);
  HS_RUN(test_shader_chain_refusal_migrate_failed);
  HS_RUN(test_shader_chain_column_states_outlive_evaluation);
  HS_RUN(test_shader_chain_discrete_change_blends_columns);
  HS_RUN(test_shader_chain_held_field_keeps_one_evaluation);
  HS_RUN(test_shader_chain_state_identity_migration);
  HS_RUN(test_shader_chain_state_continuity);
  HS_RUN(test_shader_chain_operator_state_migration);
  HS_RUN(test_shader_chain_determinism);
  HS_RUN(test_shader_chain_param_names_and_budget);
  HS_RUN(test_shader_chain_paired_source_budget);
  HS_RUN(test_shader_chain_segue_preview);
  HS_RUN(test_shader_chain_departure_replay);
  HS_RUN(test_shader_chain_circle);
  HS_RUN(test_shader_chain_circle_fidelity_toggle);
  HS_RUN(test_shader_chain_late_fragment_cache_binding);
  HS_RUN(test_shader_chain_full_frame_palette_binding);
  HS_RUN(test_shader_chain_knotwork_solid_snap);
  HS_RUN(test_shader_chain_knotwork_fragment_coordinate);
  HS_RUN(test_shader_chain_paired_reader_shares_source_endpoint);
  HS_RUN(test_shader_chain_composed_frame_parity);
  HS_RUN(test_shader_chain_composed_frame_parity_affine_through_warp);
  HS_RUN(test_shader_chain_instantaneous_clips_match_full_render);
  HS_RUN(test_shader_chain_columns_follow_sweep_time);
  HS_RUN(test_shader_chain_segmented_matches_single_engine);
  HS_RUN(test_shader_chain_discrete_changes_reset_history);
  HS_RUN(test_shader_chain_fidelity_toggle_keeps_history);
  HS_RUN(test_shader_chain_palettes_blend_across_the_frame);
  HS_RUN(test_shader_chain_topology_change_blends_across_the_frame);
  HS_RUN(test_shader_chain_column_params_interpolate);
  HS_RUN(test_shader_chain_operator_states_sample_clocks);
  HS_RUN(test_shader_chain_effect_registers_params);
  HS_RUN(test_shader_chain_parameter_admission);
  HS_RUN(test_shader_chain_edge_distance_admission);
  HS_RUN(test_shader_chain_projection_plane_bound);
  HS_RUN(test_shader_chain_warp_plane_bound);
  HS_RUN(test_shader_chain_plane_growth_admission);
  HS_RUN(test_shader_chain_source_preview_refusals);
  HS_RUN(test_shader_chain_manual_write_ends_preview);
  HS_RUN(test_shader_chain_effect_rebind_generation);
  HS_RUN(test_shader_chain_effect_refusal_keeps_schema);
  HS_RUN(test_shader_chain_pause_semantics);
  HS_RUN(test_shader_chain_modulation_bake_cache);
  HS_RUN(test_shader_chain_modulation_slot_reuse);
  HS_RUN(test_shader_chain_modulation_clock_lifecycle);
  HS_RUN(test_shader_chain_modulation_combinations);
  HS_RUN(test_shader_chain_modulation_temporal_endpoints);
  HS_RUN(test_shader_chain_modulation_endpoint_identity);
  HS_RUN(test_shader_chain_modulation_preset_morph);
  HS_RUN(test_shader_chain_status_names);
  HS_RUN(test_shader_chain_modulation_accessor_keeps_parameters);
  HS_RUN(test_shader_chain_snapshot_roundtrip);
  HS_RUN(test_shader_chain_snapshot_refusals);
  HS_RUN(test_shader_chain_runtime_codec_refusals);
  HS_RUN(test_shader_chain_modulation_snapshot_identity);
  return fixture.result();
}

} // namespace shader_chain_tests
} // namespace hs_test
