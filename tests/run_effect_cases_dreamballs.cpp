/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Dreamballs test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/dreamballs_cases.h"

namespace hs_test::effects_tests {

void run_effect_case_dreamballs_temporal_source_oracle() {
  HS_RUN(run_case, test_dreamballs_temporal_source_oracle);
}

void run_effect_case_dreamballs_column_work_is_bounded() {
  HS_RUN(run_case, test_dreamballs_column_work_is_bounded);
}

void run_effect_case_dream_balls_white_box_check_orbit_bounds() {
  HS_RUN(run_case, DreamBallsWhiteBox::check_orbit_bounds);
}

void run_effect_case_dreamballs_max_edge_solid_render() {
  HS_RUN(run_case, test_dreamballs_max_edge_solid_render);
}

void run_effect_case_dreamballs_retained_history_resets() {
  HS_RUN(run_case, test_dreamballs_retained_history_resets);
}

void run_effect_case_dreamballs_preset_cycle_bookkeeping() {
  HS_RUN(run_case, test_dreamballs_preset_cycle_bookkeeping);
}

void run_effect_case_dreamballs_base_mesh_selector() {
  HS_RUN(run_case, test_dreamballs_base_mesh_selector);
}

void run_effect_case_dreamballs_weave_topology() {
  HS_RUN(run_case, test_dreamballs_weave_topology);
}

void run_effect_case_dreamballs_weave_topology_schema() {
  HS_RUN(run_case, test_dreamballs_weave_topology_schema);
}

void run_effect_case_dreamballs_under_gap_alpha_fades_edge_tail() {
  HS_RUN(run_case, test_dreamballs_under_gap_alpha_fades_edge_tail);
}
void run_effect_case_dreamballs_defect_weave_renders() {
  HS_RUN(run_case, test_dreamballs_defect_weave_renders);
}

void run_effect_case_dreamballs_respawn_fires_and_honors_pause() {
  HS_RUN(run_case, test_dreamballs_respawn_fires_and_honors_pause);
}

void run_effect_case_dreamballs_select_mid_fade_in_finishes_fade() {
  HS_RUN(run_case, test_dreamballs_select_mid_fade_in_finishes_fade);
}

void run_effect_case_dreamballs_select_mid_fade_out_respawns() {
  HS_RUN(run_case, test_dreamballs_select_mid_fade_out_respawns);
}

void run_dreamballs_cases() {
  run_effect_case_dreamballs_temporal_source_oracle();
  run_effect_case_dreamballs_column_work_is_bounded();
  run_effect_case_dream_balls_white_box_check_orbit_bounds();
  run_effect_case_dreamballs_max_edge_solid_render();
  run_effect_case_dreamballs_retained_history_resets();
  run_effect_case_dreamballs_preset_cycle_bookkeeping();
  if (effects_full_suite()) {
    run_effect_case_dreamballs_base_mesh_selector();
    run_effect_case_dreamballs_weave_topology();
    run_effect_case_dreamballs_weave_topology_schema();
    run_effect_case_dreamballs_under_gap_alpha_fades_edge_tail();
    run_effect_case_dreamballs_defect_weave_renders();
    run_effect_case_dreamballs_respawn_fires_and_honors_pause();
    run_effect_case_dreamballs_select_mid_fade_in_finishes_fade();
    run_effect_case_dreamballs_select_mid_fade_out_respawns();
  }
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the dreamballs effect cases.
 * @return Module failure count. */
int run_dreamballs_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_dreamballs_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
