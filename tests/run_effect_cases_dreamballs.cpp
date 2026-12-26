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

void run_dreamballs_cases() {
  HS_RUN(run_case, test_dreamballs_temporal_source_oracle);
  HS_RUN(run_case, test_dreamballs_column_work_is_bounded);
  HS_RUN(run_case, DreamBallsWhiteBox::test_orbit_bounds);
  HS_RUN(run_case, test_dreamballs_max_edge_solid_render);
  HS_RUN(run_case, test_dreamballs_retained_history_resets);
  HS_RUN(run_case, test_dreamballs_preset_cycle_bookkeeping);
  if (effects_full_suite()) {
    HS_RUN(run_case, test_dreamballs_base_mesh_selector);
    HS_RUN(run_case, test_dreamballs_weave_topology);
    HS_RUN(run_case, test_dreamballs_weave_topology_schema);
    HS_RUN(run_case, test_dreamballs_defect_weave_renders);
    HS_RUN(run_case, test_dreamballs_respawn_fires_and_honors_pause);
    HS_RUN(run_case, test_dreamballs_select_mid_fade_in_finishes_fade);
    HS_RUN(run_case, test_dreamballs_select_mid_fade_out_respawns);
  } else {
    report_omitted_full_cases("dreamballs");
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
