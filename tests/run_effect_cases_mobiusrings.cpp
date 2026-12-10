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

void run_effect_case_mobius_rings_white_box_check_column_time_oracle() {
  HS_RUN(MobiusRingsWhiteBox::check_column_time_oracle);
}

void run_effect_case_mobius_rings_white_box_check_device_clip_work() {
  HS_RUN(MobiusRingsWhiteBox::check_device_clip_work);
}

void run_effect_case_mobius_rings_white_box_check_first_frame_hold() {
  HS_RUN(MobiusRingsWhiteBox::check_first_frame_hold);
}

void run_effect_case_mobius_rings_white_box_check_warp_interval() {
  HS_RUN(MobiusRingsWhiteBox::check_warp_interval);
}
void run_effect_case_mobius_rings_conformal_and_counter_rotation() {
  HS_RUN(run_case, test_mobius_rings_conformal_and_counter_rotation);
}

void run_mobiusrings_cases() {
  run_effect_case_mobius_rings_conformal_and_counter_rotation();
  run_effect_case_mobius_rings_white_box_check_column_time_oracle();
  run_effect_case_mobius_rings_white_box_check_device_clip_work();
  run_effect_case_mobius_rings_white_box_check_first_frame_hold();
  run_effect_case_mobius_rings_white_box_check_warp_interval();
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
