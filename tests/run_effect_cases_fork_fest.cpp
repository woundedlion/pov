/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief ForkFest test entry points.
 */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/fork_fest.h"

namespace hs_test::effects_tests {

void run_effect_case_fork_fest_renders_lit_frames() {
  HS_RUN(run_case, test_fork_fest_renders_lit_frames);
}

void run_effect_case_fork_fest_param_edits_and_color_modes() {
  HS_RUN(run_case, test_fork_fest_param_edits_and_color_modes);
}

void run_effect_case_fork_fest_all_presets_render_lit() {
  HS_RUN(run_case, test_fork_fest_all_presets_render_lit);
}

void run_effect_case_fork_fest_capacities_zero_drops() {
  HS_RUN(run_case, test_fork_fest_capacities_zero_drops);
}

void run_fork_fest_cases() {
  run_effect_case_fork_fest_renders_lit_frames();
  run_effect_case_fork_fest_param_edits_and_color_modes();
  run_effect_case_fork_fest_all_presets_render_lit();
  run_effect_case_fork_fest_capacities_zero_drops();
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs ForkFest effect cases.
 * @return Module failure count. */
int run_fork_fest_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_fork_fest_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
