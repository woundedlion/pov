/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Mesh effect test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/hankin.h"
#include "tests/effects/islamic_stars.h"
#include "tests/effects/mesh_capture_cases.h"

namespace hs_test::effects_tests {

void run_effect_case_hankinsolids_handoff_history() {
  HS_RUN(run_case, test_hankinsolids_handoff_history);
}

void run_effect_case_hankinsolids_strap_luts_allocate_only_while_blending() {
  HS_RUN(run_case, test_hankinsolids_strap_luts_allocate_only_while_blending);
}

void run_effect_case_hankinsolids_interlace_motion_is_seam_free() {
  HS_RUN(run_case, test_hankinsolids_interlace_motion_is_seam_free);
}

void run_effect_case_hankinsolids_seam_copies_are_one_polygon() {
  HS_RUN(run_case, test_hankinsolids_seam_copies_are_one_polygon);
}

void run_effect_case_hankinsolids_morph_motion_is_seam_free() {
  HS_RUN(run_case, test_hankinsolids_morph_motion_is_seam_free);
}

void run_effect_case_islamicstars_ripple_motion_is_seam_free() {
  HS_RUN(run_case, test_islamicstars_ripple_motion_is_seam_free);
}

void run_effect_case_islamicstars_seam_copies_are_one_polygon() {
  HS_RUN(run_case, test_islamicstars_seam_copies_are_one_polygon);
}

void run_effect_case_islamicstars_playback_motion_is_seam_free() {
  HS_RUN(run_case, test_islamicstars_playback_motion_is_seam_free);
}

void run_effect_case_islamicstars_cases() {
  HS_RUN(run_case, test_islamicstars_seed_sprite_fade_in);
  HS_RUN(run_case, test_islamicstars_opacity_shades_at_column_time);
  run_effect_case_islamicstars_ripple_motion_is_seam_free();
  run_effect_case_islamicstars_seam_copies_are_one_polygon();
  run_effect_case_islamicstars_playback_motion_is_seam_free();
  HS_RUN(run_case, test_islamicstars_build_legs_hand_their_path);
  HS_RUN(run_case, test_islamicstars_opacity_history);
  HS_RUN(run_case, test_islamicstars_burst_size_is_snapshotted_per_spawn);
  HS_RUN(run_case, test_islamicstars_seed_only_recipe);
  HS_RUN(run_case, test_islamicstars_whole_solid_spawn_drops_departed_mesh);
  HS_RUN(run_case, test_islamicstars_smooth_recipe_completion);
  HS_RUN(run_case, test_islamicstars_default_cycle_frames);
  HS_RUN(run_case, test_islamicstars_presets_cover_roster);
  HS_RUN(run_case, test_islamicstars_manual_select_cuts_build);
  HS_RUN(run_case, test_islamicstars_pause_holds_shape);
  HS_RUN(run_case, test_islamicstars_pause_mid_fade_out);

  HS_RUN(run_case, test_islamicstars_prepared_build);
  HS_RUN(run_case, test_islamicstars_prepared_ripples);
  HS_RUN(run_case, test_islamicstars_endpoint_groups);
  HS_RUN(run_case, test_islamicstars_peak_fits_scratch);
  if (effects_full_suite()) {
    HS_RUN(run_case, test_islamicstars_recipe_build_smoke);
    HS_RUN(run_case, test_islamicstars_roster_cycle_fits_budget);
    HS_RUN(run_case, test_islamicstars_dual_bridge_fits_budget);
    HS_RUN(run_case, test_islamicstars_motion_fits_scratch);
  } else {
    report_omitted_full_cases("mesh_effect");
  }
}

void run_mesh_effect_cases() {
  HS_RUN(run_case, test_hankinsolids_manual_angle_shades_sweep);
  HS_RUN(run_case, test_hankinsolids_manual_pause_holds_morph);
  HS_RUN(run_case, test_hankinsolids_handoffs_shade_at_column_time);
  run_effect_case_hankinsolids_handoff_history();
  run_effect_case_hankinsolids_strap_luts_allocate_only_while_blending();
  HS_RUN(run_case, test_hankinsolids_conway_crossfade_shades_at_column_time);
  run_effect_case_hankinsolids_interlace_motion_is_seam_free();
  run_effect_case_hankinsolids_seam_copies_are_one_polygon();
  HS_RUN(run_case, test_hankinsolids_morph_draws_carry_previous_vertices);
  run_effect_case_hankinsolids_morph_motion_is_seam_free();
  HS_RUN(run_case, test_hankinsolids_arena_budget_covers_every_solid);
  run_effect_case_islamicstars_cases();
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the mesh effect cases.
 * @return Module failure count. */
int run_mesh_effect_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_mesh_effect_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
