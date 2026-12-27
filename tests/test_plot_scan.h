/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Unit tests for plotting, column scans, clipping and space-time helpers.
 */
#pragma once
/** @file
 * @brief Plot/scan test module registration.
 */
#include "tests/plot_scan/sampling_fixture.h"
#include "tests/plot_scan/geodesic_trig.h"
#include "tests/plot_scan/raster_fixture.h"
#include "tests/plot_scan/line.h"
#include "tests/plot_scan/row_clip.h"
#include "tests/plot_scan/row_spans.h"
#include "tests/plot_scan/column_spans.h"
#include "tests/plot_scan/mesh_edges.h"
#include "tests/plot_scan/screen_step.h"
#include "tests/plot_scan/ring.h"
#include "tests/plot_scan/multiline_sample.h"
#include "tests/plot_scan/multiline_draw.h"
#include "tests/plot_scan/star_sampling.h"
#include "tests/plot_scan/shape_definitions.h"
#include "tests/plot_scan/rasterize.h"
#include "tests/plot_scan/particles.h"
#include "tests/plot_scan/planar_metric.h"
#include "tests/plot_scan/single_pass.h"
#include "tests/plot_scan/planar_chords.h"
#include "tests/plot_scan/projected_entry.h"
#include "tests/plot_scan/timed_mesh.h"
#include "tests/plot_scan/column_cull.h"
#include "tests/plot_scan/temporal_poses.h"
#include "tests/plot_scan/temporal_motion.h"
#include "tests/plot_scan/temporal_crossings.h"
#include "tests/plot_scan/temporal_swept.h"
#include "tests/plot_scan/point_route.h"
#include "tests/plot_scan/column_chunk.h"
#include "tests/plot_scan/column_pipeline.h"
#include "tests/plot_scan/column_forward.h"
#include "tests/plot_scan/placed.h"
#include "tests/plot_scan/branch_forest.h"

namespace hs_test {
namespace plot_scan_tests {

/**
 * @brief Runs every plot/scan sampling test in this module.
 * @return Number of failed assertions reported across the module's tests.
 */
inline int run_plot_scan_tests() {
  hs_test::ModuleFixture fixture("plot_scan");
  HS_RUN(test_cap_ring_arc_contains_cap_knots);
  HS_RUN(test_swept_bump_arc_contains_footprint_knots);

  HS_RUN(hs_test::test_reference_row_displacement_is_analytic);
  HS_RUN(hs_test::test_temporal_oracle_displacement_branches);
  HS_RUN(hs_test::test_temporal_oracle_uses_whole_frame_endpoint_budget);
  HS_RUN(test_column_short_arc_length);
  HS_RUN(test_column_chunk_capacity_boundary);
  HS_RUN(test_retained_endpoint_lifecycle);
  HS_RUN(test_rotation_vector_endpoints);
  HS_RUN(test_timed_projected_entry_bypasses_world);
  HS_RUN(test_timed_edge_endpoint_registers);
  HS_RUN(test_timed_mesh_endpoint_cache);
  HS_RUN(test_column_edge_quality);
  HS_RUN(test_column_polar_arc_coverage);
  HS_RUN(test_column_long_polar_edge_finishes);
  HS_RUN(test_column_polar_edge_budget_per_arm);
  HS_RUN(test_column_crossing_parameter_bound);
  HS_RUN(test_quadratic_screen_capture_meets_surface);
  HS_RUN(test_column_basis_crossing_orientation);
  HS_RUN(test_column_walk_arm_boundary_coverage);
  HS_RUN(test_column_walk_terminal_on_shrinking_edge);
  HS_RUN(test_column_blended_length_bound);
  HS_RUN(test_column_crossing_endpoints_stay_in_swept_arc);
  HS_RUN(test_column_bands_contain_tap_reach);
  HS_RUN(test_column_edge_cull_is_conservative);
  HS_RUN(test_column_edge_cull_keeps_padded_point_sets);
  HS_RUN(test_column_edge_cull_honors_render_margin);
  HS_RUN(test_column_physical_north_cap);
  HS_RUN(test_column_directional_spacing_certificate);
  HS_RUN(test_column_single_lattice_sample);
  HS_RUN(test_column_steady_lattice);
  HS_RUN(test_plot_steady_edge_matches_point_route);
  HS_RUN(test_column_source_basis_transport);
  HS_RUN(test_reversing_edge_history);
  HS_RUN(test_column_uniform_color_preserves_age);
  HS_RUN(test_column_uniform_color_seam_registers);
  HS_RUN(test_column_capture_reads_vertex_paths);
  HS_RUN(test_column_plan_covers_lit_columns);
  HS_RUN(test_column_plan_bounds_unmodelled_short_edge);
  HS_RUN(test_column_mesh_batch_cull);
  HS_RUN(test_column_single_splat_motion_gate);
  HS_RUN(test_column_basis_normalization);
  HS_RUN(test_stationary_column_mesh_skips_geometry_cache);
  HS_RUN(test_column_walk_chained_ring_plots_vertices_once);
  HS_RUN(test_column_local_lattice_joint_brightness);
  HS_RUN(test_column_walk_seam_taps_shade_at_their_times);
  HS_RUN(test_column_walk_reversing_longitude);
  HS_RUN(test_column_walk_keeps_moving_edge_row_taps);
  HS_RUN(test_column_walks_splat_without_anti_aliasing_stage);
  HS_RUN(test_ring_column_walk_through_rigid_world_stages);
  HS_RUN(test_column_splat_sink_respects_world_hole);
  HS_RUN(test_mesh_column_walk_draws_every_copy);
  HS_RUN(test_column_walks_map_non_rigid_stages_forward);
  HS_RUN(test_growing_ring_forward_column_radii);
  HS_RUN(test_growing_ring_progress_follows_supplied_basis);
  HS_RUN(test_forward_lattice_is_gap_free);
  HS_RUN(test_forward_lattice_replays_cached_knots);
  HS_RUN(test_forward_edges_reuse_end_maps);
  HS_RUN(test_forward_edges_between_captures);
  HS_RUN(test_forward_edges_group_column_times);
  HS_RUN(test_forward_knots_follow_local_arc);
  HS_RUN(test_column_walks_record_into_world_trails);
  HS_RUN(test_placed_ring_lands_at_column_time);
  HS_RUN(test_placed_line_keeps_distinct_ends);
  HS_RUN(test_forward_edges_hoist_leading_placement);
  HS_RUN(test_placed_ring_shades_local_positions);
  HS_RUN(test_placed_ring_respects_clip_band);
  HS_RUN(test_placed_ring_preserves_mask_order);
  HS_RUN(test_placed_static_edges_read_once_per_edge);
  HS_RUN(test_trail_gate_uses_motion_region);
  HS_RUN(test_four_regular_and_medial_edge_extraction);
  HS_RUN(test_sampling_surface_arm_seam_geometry);
  HS_RUN(test_point_route_polar_sweep_support);
  HS_RUN(test_geometry_callback_aggregate_contract);
  HS_RUN(test_point_route_piece_tap_policy);
  HS_RUN(test_point_route_physical_speed_covers_equator_cell);
  HS_RUN(test_point_route_small_chord_certificate);
  HS_RUN(test_point_route_physical_curvature_bound);
  HS_RUN(test_point_route_oracle_rejects_missing_pass);
  HS_RUN(test_point_route_near_antipodal_terminates);
  HS_RUN(test_point_route_curved_cap_enters_clip);
  HS_RUN(test_point_route_matches_column_oracle);
  HS_RUN(test_point_route_curved_poles_preserve_support);
  HS_RUN(test_point_route_gate_keeps_visible_taps);
  HS_RUN(test_point_route_culls_hidden_paths);
  HS_RUN(test_point_route_shades_at_pass_time);
  HS_RUN(test_steady_edge_plots_lattice_points);
  HS_RUN(test_steady_edge_untimed_shading_reuses_color);

  HS_RUN(test_history_turn_bounds_and_stationary_components);
  HS_RUN(test_pose_table_follows_history_path);
  HS_RUN(test_pose_table_holds_a_still_history);
  HS_RUN(test_pose_table_rotates_between_column_times);
  HS_RUN(test_column_poses_match_endpoint_slerp);
  HS_RUN(test_interpolants_bound_rotation);
  HS_RUN(test_interpolants_bound_turning);
  HS_RUN(test_interpolants_bound_meridian);
  HS_RUN(test_interpolants_bound_orbit);
  HS_RUN(test_interpolants_bound_curved_path);
  HS_RUN(test_interpolants_bound_loxodrome);
  HS_RUN(test_interpolants_bound_warped_great_circle);
  HS_RUN(test_vertex_motion_carries_frame_ends);
  HS_RUN(test_rotation_chord_bound_covers_unit_vectors);
  HS_RUN(test_arm_passes_match_brute_force);
  HS_RUN(test_arm_passes_extend_to_frame_ends);
  HS_RUN(test_crossings_end_reach_boundary);
  HS_RUN(test_piecewise_arm_passes_match_brute_force);
  HS_RUN(test_piecewise_inner_knot_pass_emitted_once);
  HS_RUN(test_model_track_guard_bounds_true_passes);
  HS_RUN(test_model_track_splits_or_refuses_near_poles);
  HS_RUN(test_swept_bounds_cover_moving_edges);
  HS_RUN(test_swept_heights_refuse_wide_spreads);

  HS_RUN(test_geodesic_sincos_bit_parity);
  HS_RUN(test_line_sample_endpoints_and_unit_length);
  HS_RUN(test_line_sample_interior_between_endpoints);
  HS_RUN(test_line_sample_degenerate_segment);
  HS_RUN(test_line_sample_antipodal_stable_axis);
  HS_RUN(test_line_sample_near_antipodal_ulp_stable_axis);

  HS_RUN(test_clip_could_intersect_y);
  HS_RUN(test_clip_x_band_topologies);
  HS_RUN(test_clip_x_wrap_matches_modulo);
  HS_RUN(test_row_span_covers_arc_bulge);
  HS_RUN(test_cap_may_touch_clip_is_conservative);
  HS_RUN(test_planar_star_cap_keeps_aa_row);
  HS_RUN(test_visible_chunk_mask_covers_sampled_ring);
  HS_RUN(test_chunk_mask_padding_exact_masks);
  HS_RUN(test_for_each_chunk_span_tiles_columns);
  HS_RUN(test_clip_arcs_overlap);
  HS_RUN(test_col_span_rejects_ill_conditioned_pole);
  HS_RUN(test_col_span_covers_arc);
  HS_RUN(test_bilinear_clip_tap_oracle_companions);
  HS_RUN(test_edge_visible_in_clip_is_conservative);
  HS_RUN(test_rasterize_column_cull_pixel_parity);
  HS_RUN(test_mesh_edge_gate_pixel_parity);
  HS_RUN(test_rasterize_window_preserves_terminal_sample);
  HS_RUN(test_short_geodesic_arc_lengths);
  HS_RUN(test_rasterize_short_edge_windows);
  HS_RUN(test_mesh_dissolve_masks_partition_edges);
  HS_RUN(test_gate_trail_column_cull_honors_unbounded_edge);
  HS_RUN(test_raw_geodesic_edge_gate_parity);
  HS_RUN(test_finish_col_span_one_period);
  HS_RUN(test_wrap_one_period_matches_modulo);
  HS_RUN(test_cartesian_quadrant_gate_classification);
  HS_RUN(test_cartesian_latitude_gate_covers_row_map_error);
  HS_RUN(test_cartesian_quadrant_gate_is_conservative);
  HS_RUN(test_cartesian_quadrant_gate_full_row_margin_falls_back);
  HS_RUN(test_gate_trail_edges_matches_edge_visible);
  HS_RUN(test_mesh_clip_cut_separates_band);
  HS_RUN(test_rasterize_gate_bits_pixel_parity);
  HS_RUN(test_screen_step_matches_analytic_unclamped);
  HS_RUN(test_edge_fits_one_dot_is_conservative);
  HS_RUN(test_antialiased_dot_clip_footprint);
  HS_RUN(test_geodesic_edge_gate_keeps_upper_antialias_tap);
  HS_RUN(test_antialiased_dot_gate_matches_antialias_taps);

  HS_RUN(test_ring_count_sampling_matches_phase_and_arc);
  HS_RUN(test_ring_sample_lut_matches_direct);
  HS_RUN(test_ring_draw_stride_tracks_full_grid);
  HS_RUN(test_ring_draw_accepts_direct_sink);
  HS_RUN(test_ring_samplers_follow_supplied_basis);
  HS_RUN(test_ring_quarter_turns_start_at_phase_origin);
  HS_RUN(test_ring_collapsed_endpoints_sample_axis_point);
  HS_RUN(test_regular_shape_corner_frame_folds_past_equator);
  HS_RUN(test_polygon_corners_follow_definition);
  HS_RUN(test_star_corners_follow_definition);
  HS_RUN(test_star_continuous_tips_follow_supplied_basis);
  HS_RUN(test_flower_vertices_and_petals_follow_definition);
  HS_RUN(test_distorted_ring_shift_lands_at_progress);
  HS_RUN(test_scan_star_v0_is_corner_progress);
  HS_RUN(test_planar_chords_match_rasterize_brightness);
  HS_RUN(test_planar_chords_pole_split_matches_whole_star);
  HS_RUN(test_planar_band_split_matches_whole_polyline);

  HS_RUN(test_multiline_sample_arclength_param);

  HS_RUN(test_star_sample_radius_trig_parity);
  HS_RUN(test_star_continuous_matches_standard_near_side);
  HS_RUN(test_star_continuous_crosses_equator);
  HS_RUN(test_star_continuous_collapses_at_antipode);

  // rasterize() control-flow coverage.
  HS_RUN(test_rasterize_subpixel_open_segment_plots_both_endpoints);
  HS_RUN(test_rasterize_empty_edge_flags);
  HS_RUN(test_rasterize_open_segment_gap_free);
  HS_RUN(test_rasterize_closed_loop_gap_free_no_dup);
  HS_RUN(test_rasterize_antipodal_seam_planar_falls_back_geodesic);
  HS_RUN(test_rasterize_planar_segment_gap_free_arclength);
  HS_RUN(test_rasterize_planar_arc_registers_track_drawn_arc);
  HS_RUN(test_planar_sampler_from_cull_parity);
  HS_RUN(test_rasterize_planar_policy_parity);
  HS_RUN(test_rasterize_register_copy_follows_interpolate_registers);
  HS_RUN(test_rasterize_scratch_bound_covers_step_caches);
  HS_RUN(test_rasterize_planar_arc_registers_skip_culled_segments);
  HS_RUN(test_rasterize_sampling_follows_world_transforms);
  HS_RUN(test_pipeline_screen_step_stationary_returns_base_step);
  HS_RUN(test_screen_step_axes_match_stage_walk);
  HS_RUN(test_rasterize_cull_follows_filter_orientation);

  HS_RUN(test_particle_system_draws_active_trails_with_registers);
  HS_RUN(test_particle_system_empty_zero_lifetime_is_noop);
  HS_RUN(test_particle_system_skips_unrenderable_trails);
  HS_RUN(test_particle_system_direct_trail_materialization_registers);
  HS_RUN(test_particle_system_sparse_history_live_tip);
  HS_RUN(test_particle_system_v0_zero_at_oldest_sample);
  HS_RUN(test_particle_system_custom_v2_mapper);
  HS_RUN(test_particle_system_direct_trail_materialization_output_parity);
  HS_RUN(test_particle_system_deferred_shader_parity_and_skip);
  HS_RUN(test_particle_system_fused_optional_deferred_shader);
  HS_RUN(test_particle_system_gate_pixel_parity_random_trails);
  HS_RUN(test_particle_system_subpixel_trail_dot_parity);

  HS_RUN(test_azimuthal_project_radius_is_geodesic_angle);
  HS_RUN(test_azimuthal_roundtrip_identity);
  HS_RUN(test_azimuthal_unproject_hits_great_circle_point);
  HS_RUN(test_planar_arc_length_preserves_short_chords);
  HS_RUN(test_planar_arc_length_matches_fine_quadrature);
  HS_RUN(test_dual_metric_radial_vs_azimuthal);
  HS_RUN(test_planar_arc_cumul_monotone_and_endpoints);

  HS_RUN(test_multiline_draw_covers_only_its_geodesic_edges);
  HS_RUN(test_arc_angular_distance_clamps_to_minor_arc);
  HS_RUN(test_multiline_draw_closed_adds_the_seam_edge);
  HS_RUN(test_plot_line_over_pole_reaches_row0);
  HS_RUN(test_plot_line_antipodal_replay_parameter);

  HS_RUN(test_planar_sampler_halves_have_equal_arc);
  HS_RUN(test_planar_one_pass_matches_forward_difference);
  HS_RUN(test_planar_one_pass_tangent_is_forward_and_orthogonal);
  HS_RUN(test_rasterize_single_pass_planar_matches_two_pass);
  HS_RUN(test_rasterize_single_pass_closed_loop_matches_two_pass);
  HS_RUN(test_rasterize_single_pass_balances_terminal_interval);
  HS_RUN(test_rasterize_step_budget_backstop_finishes_segment);
  HS_RUN(test_rasterize_second_backstop_stops_and_plots_terminal);
  HS_RUN(test_rasterize_default_sampling_policy_parity);
  HS_RUN(test_rasterize_replay_sampling_policy_matches_single_pass);
  HS_RUN(test_rasterize_balanced_sampling_keeps_one_dot_edges);
  HS_RUN(test_polar_stroke_alpha_is_bounded);
  HS_RUN(test_polar_stroke_mass_matches_sampled_path);
  HS_RUN(test_polar_stroke_covers_shallow_crossings);
  HS_RUN(test_polar_stroke_wraps_negative_column_window);
  HS_RUN(test_rasterize_balanced_sampling_density_and_alpha);
  HS_RUN(test_rasterize_balanced_pole_guard);
  HS_RUN(test_rasterize_balanced_geodesic_density_and_alpha);
  HS_RUN(test_rasterize_balanced_high_alpha_saturates);
  HS_RUN(test_rasterize_balanced_star_visual_budget);
  HS_RUN(test_rasterize_single_pass_geodesic_endpoints_and_omit_end);
  HS_RUN(test_rasterize_single_pass_geodesic_stress_arcs_are_gap_free);
  HS_RUN(test_rasterize_single_pass_geodesic_quadrant_clip_parity);

  HS_RUN(test_branch_forest_frame_time_clip_band_parity);
  HS_RUN(test_branch_forest_frame_time_piece_split_parity);
  HS_RUN(test_branch_forest_piece_split_preserves_plot_count);
  HS_RUN(test_branch_forest_owned_fork_pivot_plots_once);
  HS_RUN(test_branch_forest_reordered_child_root_plots_once);
  HS_RUN(test_branch_forest_isolated_node_plots_once);
  HS_RUN(test_branch_forest_growing_length_increases_with_time);
  HS_RUN(test_branch_forest_column_time_zero_spin_matches_frame_time);
  HS_RUN(test_branch_forest_column_time_continuation_matches_single_run);
  HS_RUN(test_branch_forest_column_time_spin_growth);
  HS_RUN(test_branch_forest_column_time_mobius);
  HS_RUN(test_branch_forest_column_time_gates_midframe_birth);
  HS_RUN(test_branch_forest_column_time_records_world_history);
  HS_RUN(test_forward_polyline_vertex_taps_cover_both_arms);
  HS_RUN(test_scan_branch_forest_joined_continuation_split);
  HS_RUN(test_scan_branch_forest_wide_graft_clip);
  HS_RUN(test_scan_branch_forest_folded_run_coverage);
  HS_RUN(test_scan_branch_forest_isolated_single_shading);
  HS_RUN(test_scan_branch_forest_isolated_polar_cull);
  HS_RUN(test_scan_branch_forest_isolated_band_parity);
  HS_RUN(test_scan_branch_forest_isolated_stationary_orientation);
  HS_RUN(test_scan_branch_forest_run_joint);
  HS_RUN(test_scan_branch_forest_stale_join);
  HS_RUN(test_scan_branch_forest_plot_transition);
  HS_RUN(test_scan_branch_forest_thin_profile_through_mobius);
  HS_RUN(test_scan_branch_forest_gates_second_member_birth);
  HS_RUN(test_scan_branch_forest_batched_growth_matches_single_members);
  HS_RUN(test_scan_branch_forest_owns_joined_members);
  HS_RUN(test_scan_branch_forest_joins_forked_child);
  HS_RUN(test_scan_branch_forest_joined_clip);
  HS_RUN(test_scan_branch_forest_flat_surface_ages_column_invariant);

  return fixture.result();
}

} // namespace plot_scan_tests
} // namespace hs_test
