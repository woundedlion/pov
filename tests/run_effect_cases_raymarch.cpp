/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Raymarch test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/raymarch_cases.h"

namespace hs_test::effects_tests {

void run_raymarch_cases() {
  HS_RUN(run_case, test_raymarch_volume_random_walks_are_independent);
  HS_RUN(run_case, test_raymarch_preset_and_placement_solids);
  HS_RUN(run_case, test_raymarch_surface_frame_uv);
  HS_RUN(run_case,
         test_raymarch_volume_columns_fit_through_replicate_and_orient);
  HS_RUN(run_case, test_raymarch_palette_wrap);
  HS_RUN(run_case, test_raymarch_lighting_and_palette_at_column_time);
  HS_RUN(run_case, test_raymarch_hue_noise_at_column_time);
  if (effects_full_suite()) {
    HS_RUN(run_case, test_raymarch_unit_bounds_contains_twisted_tube);
  } else {
    report_omitted_full_cases("raymarch");
  }
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the raymarch effect cases.
 * @return Module failure count. */
int run_raymarch_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_raymarch_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
