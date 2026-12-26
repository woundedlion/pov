/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Dynamo test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/dynamo_cases.h"
#include "tests/effects/dynamo_temporal.h"

namespace hs_test::effects_tests {

void run_dynamo_cases() {
  HS_RUN(DynamoTemporalOracle::test_wipe_seam);
  HS_RUN(run_case, test_dynamo_column_time_oracle);
  HS_RUN(run_case, test_dynamo_column_time_first_frame_and_reset);
  HS_RUN(DynamoWhiteBox::test_gap_reduction_uses_shortest_path);
  HS_RUN(DynamoWhiteBox::test_overlapping_wipes_stay_in_range);
  HS_RUN(DynamoWhiteBox::test_wipe_band_colors);
  HS_RUN(DynamoWhiteBox::test_trail_cap_recovery);
  HS_RUN(DynamoWhiteBox::test_single_frame_trail_is_lit);
  HS_RUN(run_case, test_dynamo_emitted_points_counts_ring_seeds);
  if (effects_full_suite()) {
    HS_RUN(run_case, test_dynamo_trail_ceiling_bounds_the_ring);
  } else {
    report_omitted_full_cases("dynamo");
  }
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the dynamo effect cases.
 * @return Module failure count. */
int run_dynamo_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_dynamo_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
