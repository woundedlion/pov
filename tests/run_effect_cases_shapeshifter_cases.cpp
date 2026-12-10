/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Shapeshifter cases test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/shape_shifter.h"

namespace hs_test::effects_tests {

void run_effect_case_shapeshifter_preset_defaults() {
  HS_RUN(run_case, test_shapeshifter_preset_defaults);
}

void run_effect_case_shapeshifter_slider_selections_render() {
  HS_RUN(run_case, test_shapeshifter_slider_selections_render);
}

void run_shapeshifter_cases_cases() {
  run_effect_case_shapeshifter_preset_defaults();
  run_effect_case_shapeshifter_slider_selections_render();
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the shapeshifter effect cases.
 * @return Module failure count. */
int run_shapeshifter_cases_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_shapeshifter_cases_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
