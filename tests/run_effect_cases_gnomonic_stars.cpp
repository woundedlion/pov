/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Gnomonic stars test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/gnomonic_stars.h"

namespace hs_test::effects_tests {

void run_effect_case_gnomonicstars_radius_px_covers_both_axes() {
  HS_RUN(run_case, test_gnomonicstars_radius_px_covers_both_axes);
}

void run_effect_case_gnomonicstars_spiral_cache_invalidation() {
  HS_RUN(run_case, test_gnomonicstars_spiral_cache_invalidation);
}

void run_effect_case_gnomonicstars_stars_drift_from_last_draw() {
  HS_RUN(run_case, test_gnomonicstars_stars_drift_from_last_draw);
}

void run_gnomonic_stars_cases() {
  run_effect_case_gnomonicstars_radius_px_covers_both_axes();
  run_effect_case_gnomonicstars_spiral_cache_invalidation();
  run_effect_case_gnomonicstars_stars_drift_from_last_draw();
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the gnomonic stars effect cases.
 * @return Module failure count. */
int run_gnomonic_stars_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_gnomonic_stars_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
