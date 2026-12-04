/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file h_offset_check.cpp
 * @brief Render smoke tests and south-pole clip checks for a three-row height offset.
 * @details Built separately because the latitude and trigonometry LUTs depend on the offset.
 */
#include "core/engine/engine.h"
#include "effects/Comets.h"
#include "effects/RingSpin.h"
#include "tests/pixel_test_util.h"
#include "tests/test_h_offset_renorm.h"
#include <memory>

/** @brief Checks that an effect emits light after startup at the configured height offset.
 * @tparam E Effect template parameterized by canvas width and height.
 * @param name Effect name for assertion context.
 */
template <template <int, int> class E>
void render_offset_effect(const char *name) {
  HS_CONTEXT(name);
  hs_test::reset_globals();
  auto effect = std::make_unique<E<96, 20>>();
  effect->init();
  for (int frame = 0; frame < hs_test::smoke_frames(); ++frame) {
    HS_CONTEXT("frame", frame);
    hs_test::pin_frame_clock(frame);
    effect->draw_frame();
    effect->advance_display();
    if (frame > 0)
      HS_EXPECT_GT((hs_test::frame_energy<96, 20>(*effect)), uint64_t{0});
  }
}

/** @brief Runs the virtual-height offset tests.
 * @return Zero if all checks pass, otherwise one.
 */
int main() {
  if (!hs_test::require_ci_smoke_frames())
    return 1;
  int failed = 0;
  {
    hs_test::ModuleFixture fixture("offset3 effects (96x20)");
    render_offset_effect<Comets>("Comets");
    render_offset_effect<RingSpin>("RingSpin");
    failed |= fixture.result();
  }
  failed |= hs_test::h_offset_renorm::run_h_offset_renorm_tests();
  return failed ? 1 : 0;
}
