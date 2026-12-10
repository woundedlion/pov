/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Petal flow test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/petal_flow.h"
#include "tests/effects/petal_flow_oracle.h"

namespace hs_test::effects_tests {

void run_effect_case_petalflow_temporal_source_oracle() {
  HS_RUN(run_case, test_petalflow_temporal_source_oracle);
}

void run_effect_case_petalflow_parameter_edit_continuity() {
  HS_RUN(run_case, test_petalflow_parameter_edit_continuity);
}

void run_effect_case_petalflow_spawn_gap_bounded() {
  HS_RUN(run_case, test_petalflow_spawn_gap_bounded);
}

void run_effect_case_petalflow_last_free_slot() {
  HS_RUN(run_case, test_petalflow_last_free_slot);
}

void run_petal_flow_cases() {
  run_effect_case_petalflow_temporal_source_oracle();
  run_effect_case_petalflow_parameter_edit_continuity();
  if (effects_full_suite()) {
    run_effect_case_petalflow_spawn_gap_bounded();
    run_effect_case_petalflow_last_free_slot();
  }
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the petal flow effect cases.
 * @return Module failure count. */
int run_petal_flow_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_petal_flow_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
