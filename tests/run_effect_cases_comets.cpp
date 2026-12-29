/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Comets test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/comets_cases.h"

namespace hs_test::effects_tests {

void run_comets_cases() {
  HS_RUN(CometsWhiteBox::test_paths_close);
  HS_RUN(CometsWhiteBox::test_rejects_unclosable_path);
  HS_RUN(CometsWhiteBox::test_births_skip_earlier_columns);
  HS_RUN(run_case, test_comets_rollover_skipped_mid_wipe);
  HS_RUN(run_case, test_comets_trail_shades_at_column_time);
  HS_RUN(run_case, test_comets_wipe_history);
  HS_RUN(run_case, test_comets_palette_rolls_while_presets_paused);
  if (effects_full_suite()) {
    HS_RUN(run_case, test_comets_manual_preset_restarts_path);
  } else {
    report_omitted_full_cases("comets");
  }
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the comets effect cases.
 * @return Module failure count. */
int run_comets_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_comets_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
