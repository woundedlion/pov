/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Mesh feedback test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/mesh_feedback.h"

namespace hs_test::effects_tests {

void run_mesh_feedback_cases() {
  HS_RUN(run_case, test_meshfeedback_temporal_source_oracle);
  HS_RUN(run_case, test_meshfeedback_stationary_timed_source);
  HS_RUN(run_case, test_meshfeedback_base_mesh_selector);
  HS_RUN(run_case, test_meshfeedback_preset_flags_match_params);
  HS_RUN(run_case, test_meshfeedback_mesh_rebuild_reuses_storage);
  if (effects_full_suite()) {
    HS_RUN(run_case, test_meshfeedback_flush_precedes_mesh_draw);
    HS_RUN(run_case, test_meshfeedback_preset_rotation_syncs_noise);
    HS_RUN(run_case, test_meshfeedback_all_presets_arm_cut_steps);
  } else {
    report_omitted_full_cases("mesh_feedback");
  }
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the mesh feedback effect cases.
 * @return Module failure count. */
int run_mesh_feedback_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_mesh_feedback_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
