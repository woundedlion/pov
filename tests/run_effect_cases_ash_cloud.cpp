/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Ash cloud test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/ash_cloud.h"

namespace hs_test::effects_tests {

void run_effect_case_ash_cloud_value_cutout_gates_the_frame() {
  HS_RUN(run_case, test_ash_cloud_value_cutout_gates_the_frame);
}

void run_ash_cloud_cases() {
  run_effect_case_ash_cloud_value_cutout_gates_the_frame();
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the ash cloud effect cases.
 * @return Module failure count. */
int run_ash_cloud_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_ash_cloud_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
