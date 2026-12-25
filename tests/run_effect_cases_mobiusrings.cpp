/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Mobiusrings test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/mobius_rings.h"

namespace hs_test::effects_tests {

void run_mobiusrings_cases() {
  HS_RUN(run_case, test_mobius_rings_conformal_and_counter_rotation);
  HS_RUN(MobiusRingsWhiteBox::test_column_time_oracle);
  HS_RUN(MobiusRingsWhiteBox::test_device_clip_work);
  HS_RUN(MobiusRingsWhiteBox::test_first_frame_hold);
  HS_RUN(MobiusRingsWhiteBox::test_wipe_shades_at_column_time);
  HS_RUN(MobiusRingsWhiteBox::test_warp_interval);
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the mobiusrings effect cases.
 * @return Module failure count. */
int run_mobiusrings_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_mobiusrings_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
