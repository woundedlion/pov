/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Unit tests for the SDF shapes, CSG combinators and scanline cull.
 */
#pragma once

#include "tests/sdf/common.h"
#include "tests/sdf/primitives.h"
#include "tests/sdf/warped_volume.h"
#include "tests/sdf/csg_combinators.h"
#include "tests/sdf/interval_cull.h"
#include "tests/sdf/face_oracles.h"
#include "tests/sdf/polyline.h"

namespace hs_test {
namespace sdf_tests {

/** @brief Fixture with a double rejection margin for the SDF trait check. */
struct RejectMarginShape {
  static constexpr double REJECT_MARGIN = 0.125;
};
static_assert(SDF::reject_margin<RejectMarginShape> == 0.125f);
static_assert(SDF::reject_margin<int> == 0.0f);

/** @brief Knot recurrence follows analytic ring positions over a full turn. */
inline void test_knot_walk_positions() {
  const math::Basis basis =
      math::make_basis(math::make_rotation(math::X_AXIS, 0.4f), math::Y_AXIS);
  for (int n : {24, 96, 288}) {
    for (float theta : {0.01f, 0.7f, 1.57f, 3.0f}) {
      const float delta = 2.0f * math::PI_F / n;
      SDF::KnotWalk walk{basis,
                         {cosf(theta), sinf(theta), cosf(delta), sinf(delta)}};
      for (int k = 0; k < n; ++k, walk.advance()) {
        const float a = k * delta;
        const math::Vector expected = basis_point(basis, theta, a);
        const math::Vector error = walk.position() - expected;
        HS_EXPECT_NEAR(math::dot(error, error), 0.0f, 1e-9f);
      }
    }
  }
}

/** @brief Strided Catmull-Rom follows a periodic cubic Hermite curve. */
inline void test_catmull_rom_strided_properties() {
  constexpr int N = 32;
  size_t out_of_range = 0;
  const auto check_index = [&](int k) { out_of_range += k < 0 || k >= N; };
  for (int d : {1, 2, 4, 8}) {
    const auto linear = [&](int k) {
      check_index(k);
      return 2.0f * k + 3.0f;
    };
    for (int k = 0; k < N; ++k) {
      const float actual = SDF::catmull_rom_strided(linear, d, k, N);
      if (k % d == 0 || (k >= d && k + 2 * d < N))
        HS_EXPECT_EQ(actual, linear(k));
    }
    for (int offset : {0, 8, 16}) {
      const auto periodic = [&, offset](int k) {
        check_index(k);
        return sinf((k + offset) * (2.0f * math::PI_F / N));
      };
      const auto shifted = [&, offset](int k) {
        check_index(k);
        return sinf(((k + offset + N / 2) % N) * (2.0f * math::PI_F / N));
      };
      for (int k = 0; k < N; ++k) {
        HS_EXPECT_NEAR(
            SDF::catmull_rom_strided(periodic, d, (k + N / 2) % N, N),
            SDF::catmull_rom_strided(shifted, d, k, N), 2e-6f);
        if (k % d == 0)
          continue;
        const int base = (k / d) * d;
        const double p0 = periodic((base + N - d) % N), p1 = periodic(base);
        const double p2 = periodic((base + d) % N),
                     p3 = periodic((base + 2 * d) % N);
        const double t = static_cast<double>(k - base) / d, u = 1.0 - t;
        const double expected =
            u * u * ((1.0 + 2.0 * t) * p1 + t * (p2 - p0) / 2.0) +
            t * t * ((1.0 + 2.0 * u) * p2 - u * (p3 - p1) / 2.0);
        HS_EXPECT_NEAR(SDF::catmull_rom_strided(periodic, d, k, N), expected,
                       2e-6);
      }
    }
  }
  HS_EXPECT_EQ(out_of_range, size_t{0});
}

// ============================================================================
// Runner
// ============================================================================

/**
 * @brief Runs every sdf test case.
 * @return The module's failure count.
 */
inline int run_sdf_tests() {
  hs_test::ModuleFixture fixture("sdf");

  HS_RUN(test_knot_walk_positions);
  HS_RUN(test_catmull_rom_strided_properties);
  HS_RUN(test_fold_phi_in_range);
  HS_RUN(test_virtual_grid_equal_height_geometry);
  HS_RUN(test_fold_phi_negative_reflects);
  HS_RUN(test_fold_phi_above_pi_reflects);
  HS_RUN(test_fold_phi_full_range);
  HS_RUN(test_fold_phi_band_matches_circle_extent);
  HS_RUN(test_fold_phi_band_pole_crossing_poses);
  HS_RUN(test_centered_sector_angle_matches_wrap);

  HS_RUN(test_ring_roundoff_at_exact_center);
  HS_RUN(test_ring_on_centerline);
  HS_RUN(test_ring_progress_measured_from_phase_origin);
  HS_RUN(test_ring_inside_band);
  HS_RUN(test_ring_outside_band_returns_sentinel);
  HS_RUN(test_ring_just_outside_band);
  HS_RUN(test_ring_small_radius_distance_symmetric);
  HS_RUN(test_thick_ring_fades_at_band_edges);

  HS_RUN(test_distorted_ring_copies_basis);
  HS_RUN(test_distorted_ring_constant_shift_moves_centerline);
  HS_RUN(test_distorted_ring_sin_shift_varies_by_azimuth);
  HS_RUN(test_distorted_ring_flat_matches_zero_knots);
  HS_RUN(test_distorted_ring_polyline_distance_matches_bruteforce);
  HS_RUN(test_distorted_ring_capped_search_is_lower_bound);
  HS_RUN(test_distorted_ring_closes_without_a_sentinel);
  HS_RUN(test_distorted_ring_knot_extrema_tighten_band);
  HS_RUN(test_distorted_ring_past_reach_reports_far_sentinel);
  HS_RUN(test_distorted_ring_frame_distance_matches_distance);

  HS_RUN(test_polygon_at_center_inside);
  HS_RUN(test_polygon_edge_and_vertex_on_boundary);
  HS_RUN(test_polygon_far_point_outside);

  HS_RUN(test_spherical_polygon_far_outside);
  HS_RUN(test_spherical_polygon_center_and_edge_magnitude);
  HS_RUN(test_spherical_polygon_sine_distance_aa_error);
  HS_RUN(test_spherical_polygon_sine_full_interior);
  HS_RUN(test_spherical_polygon_composes_under_csg);

  HS_RUN(test_star_center_inside);
  HS_RUN(test_star_far_outside);
  HS_RUN(test_star_tip_on_boundary);

  HS_RUN(test_flower_interior_along_petal);
  HS_RUN(test_flower_petal_tip_on_boundary);
  HS_RUN(test_solid_shape_unit_angle_and_no_uv_paths);

  HS_RUN(test_inverted_fill_stays_centered);
  HS_RUN(test_inverted_fill_scans_full_sphere);

  HS_RUN(test_line_on_arc_is_inside);
  HS_RUN(test_line_on_arc_sweep);
  HS_RUN(test_line_endpoint_is_on_line);
  HS_RUN(test_line_perpendicular_off);
  HS_RUN(test_line_just_above_cross_threshold);
  HS_RUN(test_line_degenerate_zero_length);
  HS_RUN(test_line_near_coincident_endpoints_stay_point_like);

  HS_RUN(test_torus_on_centerline_is_inside);
  HS_RUN(test_torus_on_surface);
  HS_RUN(test_torus_origin_is_outside_hole);
  HS_RUN(test_torus_normal_points_outward_on_outer_rim);
  HS_RUN(test_torus_normal_points_outward_on_top);

  HS_RUN(test_twist_apply_displaces_y);
  HS_RUN(test_twist_lipschitz_identity_and_closed_form);
  HS_RUN(test_torus_twist_lipschitz_uses_calibrated_cap);
  HS_RUN(test_twist_bounding_inflation);
  HS_RUN(test_warped_ball_distance_and_normal);
  HS_RUN(test_twisted_torus_precision_above_amplitude);
  HS_RUN(test_twisted_torus_matches_recurrence);
  HS_RUN(test_twist_axis_siblings_agree);
  HS_RUN(test_tiny_twisted_torus_conservative_step);
  HS_RUN(test_warped_volume_distance_is_sphere_trace_safe);
  HS_RUN(test_warped_volume_distance_matches_lipschitz_correction);
  HS_RUN(test_twist_correct_normal_matches_field_gradient);

  HS_RUN(test_union_picks_closest_shape);
  HS_RUN(test_union_preserves_full_width_fallback);
  HS_RUN(test_union_noncoaxial_fringe);

  HS_RUN(test_subtract_inside_a_outside_b_remains_inside);
  HS_RUN(test_subtract_inside_both_becomes_outside);
  HS_RUN(test_subtract_keeps_minuend_size_when_b_wins);
  HS_RUN(test_subtract_forwards_minuend_spans);
  HS_RUN(test_subtract_star_notch_columns_survive_the_carve);

  HS_RUN(test_intersection_requires_both_inside);
  HS_RUN(test_intersection_unsorted_child_yields_every_overlap);
  HS_RUN(test_intersection_full_width_child_replays_other);
  HS_RUN(test_intersection_full_scan_emits_no_spans);
  HS_RUN(test_intersection_seam_straddle_overlaps_across_wrap_frames);

  HS_RUN(test_smooth_union_matches_union_far_from_boundary);
  HS_RUN(test_smooth_union_blends_inside_band);
  HS_RUN(test_smooth_union_solidity_follows_children);
  HS_RUN(test_sentinel_clampers_are_not_blendable);
  HS_RUN(test_csg_combinators_reject_temporary_children);

  HS_RUN(test_union_merges_overlapping_intervals);
  HS_RUN(test_union_seam_straddle_merges_overlapping_intervals);
  HS_RUN(test_nested_union_emits_every_child_arc);
  HS_RUN(test_smooth_union_uses_full_sweep_for_uncertified_children);
  HS_RUN(test_smooth_union_sweeps_leaves_by_weld_bulge);
  HS_RUN(test_smooth_union_without_swept_bounds_scans_full_rows);
  HS_RUN(test_smooth_union_cull_covers_weld_near_cap_tangency);

  HS_RUN(test_angular_repeat_matches_base_at_zero_angle);
  HS_RUN(test_angular_repeat_creates_copies);
  HS_RUN(test_angular_repeat_span_cap);
  HS_RUN(test_angular_repeat_t_is_sector_local);

  HS_RUN(test_warped_volume_bounding_distance_never_over_estimates);

  HS_RUN(test_annular_angles_bound_reference);
  HS_RUN((test_cull_covers_interior_over_orientation_grid<96, 48>));
  HS_RUN((test_cull_covers_interior_over_orientation_grid<96, 20>));
  HS_RUN(test_pole_axis_ring_bounds_skip_pole_rows);
  HS_RUN(test_linearized_ring_bounds_cover_visible_rows);
  HS_RUN(test_intersection_cull_covers_interior_over_polygon_pairs);
  HS_RUN(test_subtract_cull_covers_interior_over_leaf_pairs);
  HS_RUN(test_smooth_union_cull_covers_fringe_over_leaf_pairs);
  HS_RUN(test_smooth_union_scans_rows_past_both_children);
  HS_RUN(test_angular_repeat_non_y_axis_cull_covers_copies);
  HS_RUN(test_angular_repeat_y_axis_cull_keeps_rows_narrows_columns);
  HS_RUN(test_angular_repeat_tilted_axis_forfeits_cull);
  HS_RUN(test_line_arc_bulge_cull_covers_interior);
  HS_RUN(test_face_arc_extrema_bounds);
  HS_RUN(test_line_antipodal_cull_covers_interior);
  HS_RUN(test_line_thick_cap_past_pi_cull_covers_interior);
  HS_RUN(test_swept_cap_keeps_full_sphere_cap);
  HS_RUN(test_ring_pole_wrap_cull_covers_interior);
  HS_RUN(test_distorted_ring_cull_covers_interior_high_freq);
  HS_RUN(test_face_cull_covers_aa_fringe);
  HS_RUN(test_face_hemisphere_clip_covers_fringe);
  HS_RUN(test_face_azimuth_cull_matches_boundary_column);
  HS_RUN(test_face_vertical_margin_tracks_pixel_width);
  HS_RUN(test_face_latitude_pad_covers_fringe);
  HS_RUN(test_star_polygon_cull_covers_aa_fringe);
  HS_RUN(test_face_pole_vertex_matches_full_scan);
  HS_RUN(test_face_sector_backtrack_sign);
  HS_RUN(test_face_oracle_rejects_invalid_distances);
  HS_RUN(test_face_asymmetric_sector_matches_oracle);
  HS_RUN(test_face_randomized_sector_matches_oracle);
  HS_RUN(test_face_randomized_backtracking_matches_oracle);
  HS_RUN(test_face_tied_rows_match_oracle);
  HS_RUN(test_face_shipping_recipes_match_oracle);
  HS_RUN(test_face_handle_reuses_arena_storage);
  HS_RUN(test_face_distance_matches_exact_oracle);
  HS_RUN(test_face_convex_rejection_cutoff);
  HS_RUN(test_face_plane_box_rejection);
  HS_RUN(test_face_class_lut_matches_oracle);
  HS_RUN(test_polyline_single_member_matches_line);
  HS_RUN(test_polyline_two_members_agree_with_union);
  HS_RUN(test_polyline_bounds_and_zero_weight);
  HS_RUN(test_polyline_clip_planes_and_miss_lower_bound);
  HS_RUN(test_polyline_multi_member_distance_and_bounds);
  HS_RUN(test_from_scan_stored_matches_fresh_line_bounds);
  HS_RUN(test_from_scan_rotated_retains_interior);
  HS_RUN(test_one_pixel_half_width_row_sum_invariance);

  return fixture.result();
}

} // namespace sdf_tests
} // namespace hs_test
