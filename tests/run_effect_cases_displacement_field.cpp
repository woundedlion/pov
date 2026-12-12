/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Displacement field test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/displacement_field.h"

namespace hs_test::effects_tests {

void run_displacement_field_cases() {
  HS_RUN(run_case, test_displacement_field_retained_history_resets);
  HS_RUN(run_case, test_displacement_field_lazy_hue_table_matches_eager);
  HS_RUN(run_case, test_displacement_field_hue_table_bind_clears_knots);
  HS_RUN(run_case, test_displacement_field_ring_pool_abandoned_slot);
  HS_RUN(run_case, test_displacement_field_ring_pool_capacity_release);
  HS_RUN(run_case, test_displacement_field_footprint_covers_init);
  HS_RUN(run_case, test_displacement_field_pause_holds_phase_only);
  HS_RUN(run_case, test_displacement_field_default_cycle_frames);
  HS_RUN(run_case, test_displacement_field_preset_defaults);
  HS_RUN(run_case, test_displacement_field_manual_navigation);
  HS_RUN(run_case, test_displacement_field_ball_tuning);
  HS_RUN(run_case, test_displacement_field_automatic_cycle);
  HS_RUN(run_case, test_displacement_field_edit_cancels_departure);
  HS_RUN(run_case, test_displacement_field_startup_writes_preserve_entry);
  HS_RUN(run_case, test_displacement_field_paused_balls_deform_render);
  HS_RUN(run_case, test_displacement_field_paused_balls_keep_moving);
  HS_RUN(run_case, test_displacement_field_knot_walk_unit_near_ball);
  HS_RUN(run_case, test_displacement_field_zero_hue_scale_is_exact);
  HS_RUN(run_case, test_displacement_field_octave_bake_tracks_noise);
  HS_RUN(run_case, test_displacement_field_arm_boundaries_meet_endpoints);
  HS_RUN(run_case, test_displacement_field_single_pass_reference);
  HS_RUN(run_case, test_displacement_field_boundary_stencil);
  HS_RUN(run_case, test_displacement_field_turn_follows_large_steps);
  HS_RUN(run_case, test_displacement_field_alternate_groups_match_windows);
  if (effects_full_suite()) {
    HS_RUN(run_case, test_displacement_field_hue_table_fidelity);
    HS_RUN(run_case, test_displacement_field_hue_table_frame_fidelity);
    HS_RUN(run_case, test_displacement_field_clip_tiles_full);
    HS_RUN(run_case, test_displacement_field_ball_pool_drains_to_noise);
    HS_RUN(run_case, test_displacement_field_ball_spans_match_field);
  }
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the displacement field effect cases.
 * @return Module failure count. */
int run_displacement_field_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_displacement_field_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
