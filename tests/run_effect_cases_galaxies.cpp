/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Galaxies test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/galaxies_tests.h"

namespace hs_test::effects_tests {

void run_galaxies_cases() {
  HS_RUN(run_case, test_galaxies_spawn_along_spiral_with_orbital_velocity);
  HS_RUN(run_case, test_galaxies_orbit_speed_balances_attractor_pull);
  HS_RUN(run_case, test_galaxies_alternate_orbits_and_arm_spin);
  HS_RUN(run_case, test_galaxies_arm_contrast_and_age_fade);
  HS_RUN(run_case, test_galaxies_arm_sharpness);
  HS_RUN(run_case, test_galaxies_star_color_mix);
  HS_RUN(run_case, test_galaxies_core_fade);
  HS_RUN(run_case, test_galaxies_white_star_stays_white);
  HS_RUN(run_case, test_galaxies_emission_rate_and_capacity);
  HS_RUN(run_case, test_galaxies_share_free_slots);
  HS_RUN(run_case, test_galaxies_live_particle_count);
  HS_RUN(run_case, test_galaxies_black_hole_core_toggle);
  HS_RUN(run_case, test_galaxies_packed_orbits_match_float);
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the galaxies effect cases.
 * @return Module failure count. */
int run_galaxies_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_galaxies_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
