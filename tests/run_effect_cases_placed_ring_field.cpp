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
  HS_RUN(PlacedRingFieldWhiteBox::check_ring_and_field_share_material);
  HS_RUN(PlacedRingFieldWhiteBox::check_origin_marker_is_optional);
  HS_RUN(PlacedRingFieldWhiteBox::check_scanned_stroke_preparations_bounded);
  HS_RUN(PlacedRingFieldWhiteBox::check_fade_switches_layout_at_midpoint);
  HS_RUN(run_case, test_placed_ring_field_revisit_preset_renders);
  HS_RUN(run_case, test_placed_ring_field_rigid_flat_renders);
  HS_RUN(run_case, test_placed_ring_field_presets_render);
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the PlacedRingField effect cases.
 * @return Module failure count. */
int run_placed_ring_field_tests() {
  using namespace effects_tests;
  ModuleFixture fixture("effects");
  run_effect_case_placed_ring_field();
  return fixture.result();
}

} // namespace hs_test::module_runners
