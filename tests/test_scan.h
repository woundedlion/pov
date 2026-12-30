/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Scan test-module entry. */

#include "tests/scan/shader_draw.h"
#include "tests/scan/ring_raster.h"
#include "tests/scan/ring_stack.h"
#include "tests/scan/region_pole_lod.h"
#include "tests/scan/stroke_contract.h"
#include "tests/scan/filled_shapes.h"
#include "tests/scan/four_stroke.h"
#include "tests/scan/four_stroke_core.h"
#include "tests/scan/volume_march.h"
#include "tests/scan/circle_point.h"
#include "tests/scan/column_basis.h"
#include "tests/scan/pullback.h"
#include "tests/scan/column_time_state.h"
#include "tests/scan/mesh_capture.h"

namespace hs_test::scan_tests {

// ============================================================================
// Runner
// ============================================================================

/**
 * @brief Runs the scan tests under the "scan" module scope.
 * @return The number of test failures recorded by the module.
 */
inline int run_scan_tests() {
  hs_test::ModuleFixture fixture("scan");

  HS_RUN(test_replicated_clip_matches_full_frame);
  HS_RUN(test_scalar_ring_draw_options);
  HS_RUN(test_four_stroke_clock);
  HS_RUN(test_four_stroke_roles);
  HS_RUN(test_four_stroke_translated_strips);
  HS_RUN(test_four_stroke_directions);
  HS_RUN(test_four_stroke_nearest_edge);
  HS_RUN(test_four_stroke_metric);
  HS_RUN(test_four_stroke_contour);
  HS_RUN(test_four_stroke_coverage);
  HS_RUN(test_four_stroke_tangent_direction);
  HS_RUN(test_four_stroke_resolved_age);
  HS_RUN(test_four_stroke_fragment_registers);
  HS_RUN(test_four_stroke_line_cap_material_across_seam);
  HS_RUN(test_four_stroke_antipodal_line_progress);
  HS_RUN(test_four_stroke_disabled_star);
  HS_RUN(test_four_stroke_disabled_star_honours_window);
  HS_RUN(test_four_stroke_star_contour_error);
  HS_RUN(test_four_stroke_prepared_star);
  HS_RUN(test_four_stroke_projected_star_coverage);
  HS_RUN(test_four_stroke_projected_star_strips);
  HS_RUN(test_four_stroke_sampled_star_strips);
  HS_RUN(test_four_stroke_sampled_bounds);
  HS_RUN(test_four_stroke_birth_skips_earlier_columns);
  HS_RUN(test_four_stroke_drift_matches_turned_basis);
  HS_RUN(test_bounding_sphere_initializes_trig);
  HS_RUN(test_min_alpha_boundary);
  HS_RUN(test_scan_epilogue_contract);
  HS_RUN(test_shader_constant_fills_canvas);
  HS_RUN(test_shader_ssaa_premultiplies_partial_coverage);
  HS_RUN(test_shader_ssaa_uniform_color);
  HS_RUN(test_shader_split_ssaa_averages_subsamples);
  HS_RUN(test_shader_split_grid_directions);
  HS_RUN(test_shader_positional_maps_latitude);
  HS_RUN(test_shader_respects_clip_band);
  HS_RUN(test_shader_polar_segments);
  HS_RUN(test_shader_collapse_handoff_closed);
  HS_RUN(test_shader_crumble_splat);
  HS_RUN(test_shader_crumble_frozen_grains);
  HS_RUN(test_shader_crumble_coverage);
  HS_RUN(test_shader_crumble_motion);
  HS_RUN(test_shader_crumble_front);
  HS_RUN(test_shader_crumble_acceleration);
  HS_RUN(test_shader_melt_coordinates);
  HS_RUN(test_shader_melt_flow);
  HS_RUN(test_melt_interior_sampling);
  HS_RUN(test_ssaa_grid_sample_positions);
  HS_RUN(test_shader_column_times_over);
  HS_RUN(test_shader_column_times_over_positions);
  HS_RUN(test_shader_clip_arc_matches_predicate);
  HS_RUN(test_shader_render_x_window_matches_predicate);
  HS_RUN(test_simulate_in_slabs_orders_substeps_and_columns);
  HS_RUN(test_coalesced_spans_preserve_exclusive_end_point);
  HS_RUN(test_ring_rasterize_produces_bounded_output);
  HS_RUN(test_ring_progress_follows_supplied_basis);
  HS_RUN(test_ring_rasterize_lights_expected_row);
  HS_RUN(test_stroke_aa_is_monotone_ramp);
  HS_RUN(test_ring_rasterize_empty_clip_draws_nothing);
  HS_RUN(test_distorted_ring_flat_matches_zero_knot_raster);
  HS_RUN(test_ring_group_matches_sequential);
  HS_RUN(test_distorted_ring_candidates_outside_poles);
  HS_RUN(test_distorted_ring_stack_matches_sequential);
  HS_RUN(test_ring_stack_pool_lifecycle_and_bounds);
  HS_RUN(test_knot_alternates_interleaved_storage_footprint);
  HS_RUN(test_swept_ring_stack_boundary_is_conservative);
  HS_RUN(test_sweep_fraction_matches_half_turn_windows);
  HS_RUN(test_swept_ring_stack_matches_independent_windows);
  HS_RUN(test_distorted_ring_stack_empty_clip_skips_table);
  HS_RUN(test_fused_walks_ignore_pole_lod);
  HS_RUN(test_face_rasterize_matches_scan_region);
  HS_RUN(test_scan_shader_v2_contract);
  HS_RUN(test_bounding_sphere_grazing_ray);
  HS_RUN(test_scan_region_seam_no_double_plot);
  HS_RUN(test_scan_region_fractional_boundary_no_double_plot);
  HS_RUN(test_scan_region_clip_arc_matches_predicate);
  HS_RUN(test_pole_lod_runs_are_canvas_anchored);
  HS_RUN(test_pole_lod_run_clamps_to_max_run);
  HS_RUN(test_pole_lod_shading_matches_undecimated);
  HS_RUN(test_pole_lod_concave_face_matches_undecimated);
  HS_RUN(test_report_stretch_forwards_through_csg);
  HS_RUN(test_pole_lod_settle_block_respects_reject_margin);
  HS_RUN(test_face_cull_sentinel_respects_static_margin);
  HS_RUN(test_prepared_face_reports_match_unprepared);
  HS_RUN(test_convex_face_pole_fringe_matches_undecimated);
  HS_RUN(test_csg_stroke_aa_uses_winning_child_thickness);
  HS_RUN(test_csg_mixed_union_matches_max_composite);
  HS_RUN(test_csg_mixed_repeat);
  HS_RUN(test_csg_mixed_subtract);
  HS_RUN(test_csg_mixed_intersection_matches_min_composite);
  HS_RUN(test_csg_mixed_smooth_union_matches_welded_reports);
  HS_RUN(test_csg_wide_union_matches_leaf_composite);

  HS_RUN(test_star_pixel_placement);
  HS_RUN(test_planar_polygon_pixel_placement);
  HS_RUN(test_flower_pixel_placement);
  HS_RUN(test_solid_color_path_matches_generic);
  HS_RUN(test_spherical_sine_distance_framebuffer_error);
  HS_RUN(test_overlapping_fills_composite_blend);

  HS_RUN(test_point_draws_the_analytic_cap);
  HS_RUN(test_point_optional_azimuth);
  HS_RUN(test_pole_centred_cap_takes_the_full_row_scan);
  HS_RUN(test_circle_and_point_keep_exact_pixel_centers);
  HS_RUN(test_circle_and_point_match_their_rings);
  HS_RUN(test_circle_extent_follows_its_radius);

  HS_RUN(test_column_basis_matches_rotated_shapes);
#if HS_DISPLAY_PROFILE == 0
  HS_RUN(test_column_basis_ring_stack_matches_pole_rows);
#endif
  HS_RUN(test_column_basis_matches_rotated_solids);
  HS_RUN(test_scan_pulled_copy_sweep_bound);
  HS_RUN(test_scan_pulls_back_through_orient);
  HS_RUN(test_scan_pulls_back_through_replicas);
  HS_RUN(test_scan_pulls_back_through_orient_slice);
  HS_RUN(test_scan_pulls_back_under_column_basis);
  HS_RUN(test_scan_pulls_back_under_column_basis_through_mobius);
  HS_RUN(test_scan_pulls_back_orient_slice_under_column_basis);
  HS_RUN(test_scan_hole_before_orient);
  HS_RUN(test_scan_slice_after_orient);
  HS_RUN(test_scan_pulls_back_through_mobius);
  HS_RUN(test_scan_pulls_back_through_moving_mobius);
  HS_RUN(test_flat_four_stroke_uses_endpoint_pose);
  HS_RUN(test_scan_pulls_back_through_prepared_frame);
  HS_RUN(test_scan_pulls_back_mixed_solidity);
  HS_RUN(test_scan_pulls_back_csg_through_orient);
  HS_RUN(test_scan_walkers_pull_back_through_orient);
  HS_RUN(test_flat_mesh_world_fade);
  HS_RUN(test_mapped_mesh_polar_source);
  HS_RUN(test_mapped_mesh_tip_coverage);
  HS_RUN(test_mapped_mesh_ignores_birth_and_drift);
  HS_RUN(test_scan_walkers_pull_back_through_unitary_mobius);
  HS_RUN(test_scan_shape_helpers_pull_back_through_unitary_mobius);
  HS_RUN(test_scan_walkers_pull_back_through_stretching_mobius);
  HS_RUN(test_volume_pulls_back_through_stretching_mobius);
  HS_RUN(test_volume_mobius_reaches_widened_halo);
  HS_RUN(test_moving_ring_group_fits_through_orient_and_mobius);
  HS_RUN(test_moving_ring_group_pulls_back_at_column_times);
  HS_RUN(test_scan_walkers_compose_mobius_with_rigid_stages);
  HS_RUN(test_scan_matches_leading_placement_inverse);
  HS_RUN(test_mapped_stroke_scans_by_column_time_within_its_band);
  HS_RUN(test_column_basis_follows_history_path);
  HS_RUN(test_column_basis_segments_and_endpoints);
  HS_RUN(test_column_basis_blocks_cover_their_rotation);
  HS_RUN(test_column_shader_inputs_reload_per_column);
  HS_RUN(test_typed_column_shader_time);
  HS_RUN(test_flat_volume_shades_at_endpoint);
  HS_RUN(test_point_birth_skips_earlier_columns);
  HS_RUN(test_lit_caps_keep_swept_frames);
  HS_RUN(test_lit_caps_follow_history_rate);
  HS_RUN(test_swept_proxies_keep_lit_pixels);
  HS_RUN(test_rotate_by_matches_exact_rotation);
  HS_RUN(test_moved_proxy_intervals_follow_centre);
  HS_RUN(test_swept_cap_clip_keeps_lit_clips);
  HS_RUN(test_volume_columns_match_rotated_placements);
  HS_RUN((test_volume_read_columns_cover_hits<96, 48>));
  HS_RUN((test_volume_read_columns_cover_hits<288, 144>));
  HS_RUN(test_ring_group_previous_axes_match_column_rings);
  HS_RUN(test_normalized_chord_error_bounds_the_turn);
  HS_RUN(test_ring_group_column_rows_cover_band);
  HS_RUN(test_ring_group_column_rows_window_matches_full);
  HS_RUN(test_object_column_basis_matches_rotated_meridian);
  HS_RUN(test_ring_stack_honours_render_window);
  HS_RUN(test_cap_may_touch_window_covers_window_pixels);
  HS_RUN(test_timed_shader_reads_column_sweep_time);
  HS_RUN(test_face_palette_shader_moves_at_column_time);
  HS_RUN(test_volume_timed_shader_reads_column_sweep_time);
  HS_RUN(test_surface_column_inverts_surface_time);
  HS_RUN(test_column_basis_prepares_for_moving_state);
  HS_RUN(test_drift_matches_shape_at_column_centre);
  HS_RUN(test_settled_drift_matches_column_drift);
  HS_RUN(test_mesh_capture_unwrap);
  HS_RUN(test_capture_window_runs);
  HS_RUN(test_capture_window_faces);
  HS_RUN(test_mesh_capture_branch_zero);
  HS_RUN(test_mesh_capture_vertex);
  HS_RUN(test_vertex_arc_bounds_and_held_rescale);
  HS_RUN(test_vertex_reach_levels_and_held_vertices);
  HS_RUN(test_ripple_interior_motion_plan);
  HS_RUN(test_ripple_separated_motion_plan);
  HS_RUN(test_ripple_displaced_motion_plan);
  HS_RUN(test_ripple_overlapping_motion_plan);
  HS_RUN(test_ripple_moving_face_columns);
  HS_RUN(test_motion_plan_jump_ignores_clip);
  HS_RUN(test_endpoint_history_start);
  HS_RUN(test_plan_motion_recorded_start);
  HS_RUN(test_face_capture_interval_polar_reach);
  HS_RUN(test_mesh_capture_reuse);
  HS_RUN(test_mesh_seam_face_copies);
  HS_RUN(test_mesh_wide_face_copies);
  HS_RUN(test_mesh_deformation_shared_edges);
  HS_RUN(test_deformed_face_pads_follow_pullback);
  HS_RUN(test_swept_face_rows_cover_near_pole_fringe);
  HS_RUN(test_mesh_polar_face_sweep);
  HS_RUN(test_mesh_polar_face_windows);
  HS_RUN(test_mesh_motion_activation);
  HS_RUN(test_recorded_face_caps_match_measured_columns);
  HS_RUN(test_moving_faces_outside_clip_rows_hold);

  HS_RUN(test_transformed_volume_world_local_roundtrip);
  HS_RUN(test_volume_raymarch_silhouette_and_registers);
  HS_RUN(test_volume_draw_occluded_edge_blends_over_background);
  HS_RUN(test_volume_capped_trace_properties);
  HS_RUN(test_volume_dense_reference);
  HS_RUN(test_volume_trace_closest_stops_at_first_graze);
  HS_RUN(test_volume_probe_occluder_reports_background_graze_point);
  HS_RUN(test_volume_trace_closest_overrelax_never_skips_surface);

  return fixture.result();
}
} // namespace hs_test::scan_tests
