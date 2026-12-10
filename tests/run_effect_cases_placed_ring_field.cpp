/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief PlacedRingField test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/placed_ring_field.h"

namespace hs_test::effects_tests {

void run_effect_case_placed_ring_field() {
  HS_RUN(PlacedRingFieldWhiteBox::check_medial_crossings);
  HS_RUN(PlacedRingFieldWhiteBox::check_underpass_shading);
  HS_RUN(PlacedRingFieldWhiteBox::check_angular_fade_width);
  HS_RUN(PlacedRingFieldWhiteBox::check_registry_solids);
  HS_RUN(run_case, test_placed_ring_field_static_material);
  HS_RUN(run_case, test_placed_ring_field_material_opacity);
  HS_RUN(run_case, test_placed_ring_field_full_size);
  HS_RUN(run_case, test_placed_ring_field_material_wraps);
  HS_RUN(run_case, test_placed_ring_field_material_renders);
}

void run_placed_ring_field_cases() { run_effect_case_placed_ring_field(); }

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the PlacedRingField effect cases.
 * @return Module failure count. */
int run_placed_ring_field_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_placed_ring_field_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
