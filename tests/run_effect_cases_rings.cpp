/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Rings test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/ring_whitebox.h"
#include "tests/effects/rings_temporal.h"

namespace hs_test::effects_tests {

void run_rings_cases() {
  HS_RUN(run_case, RingShowerWhiteBox::check_temporal_rings);
  HS_RUN(run_case, ThrustersWhiteBox::check_temporal_rings);
  HS_RUN(ThrustersWhiteBox::check_warp_endpoints);
  HS_RUN(ThrustersWhiteBox::check_fire_spawns_opposed_pair);
  HS_RUN(ThrustersWhiteBox::check_collapsed_ring_falls_back_to_a_spin_axis);
  HS_RUN(ThrustersWhiteBox::check_fifo_evicts_the_oldest_pair);
  HS_RUN(ThrustersWhiteBox::check_expired_slots_retire_by_pair);
  HS_RUN(RingShowerWhiteBox::check_radius_endpoints);
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the rings effect cases.
 * @return Module failure count. */
int run_rings_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_rings_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
