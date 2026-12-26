/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief KaleidoscopeMelt composed rendering regressions.
 */
#pragma once

#include "effects/KaleidoscopeMelt.h"
#include "tests/pixel_test_util.h"
#include "tests/composed_chain_fixture.h"

namespace hs_test {
namespace kaleidoscope_melt_tests {

using effects_tests::SMALL_H;
using effects_tests::SMALL_W;
using FX = KaleidoscopeMelt<SMALL_W, SMALL_H>;

/** @brief The exported chain renders the Melt preset equivalently. */
inline void test_kaleidoscope_melt_chain_equivalence() {
#if HS_TEST_FAST_MATH
  composed_chain_tests::verify_export<FX>(0, 2, 2e-6f);
#else
  composed_chain_tests::verify_export<FX>(0);
#endif
}

/**
 * @brief The palette cache follows admission as authored color controls
 * change.
 */
inline void test_kaleidoscope_melt_cache_controls() {
  reset_globals();
  ScopedTemporalSampling temporal(true);
  pin_frame_clock(0);
  FX effect;
  effect.init();
  const auto initial = ComposedFrameWhiteBox::params(effect);
  const auto draw = [&](int frame) {
    pin_frame_clock(frame);
    effect.draw_frame();
    const auto &current = ComposedFrameWhiteBox::current_frame(effect);
    const bool cached =
        current.palette_lab_lut && current.palette_lab_lut->active;
    effect.advance_display();
    return cached;
  };
  HS_EXPECT_TRUE(draw(1));
  for (int control = 0; control < 4; ++control) {
    HS_CONTEXT("control", control);
    auto changed = initial;
    auto &color = changed.template get<"color">();
    if (control == 0)
      color.opacity_high = 1.0f;
    else if (control == 1)
      color.palette_mapping = Pullback::Color::PaletteMapping::LINEAR;
    else if (control == 2)
      changed.template get<"modulation">().modulation.mechanic.amount = 100.0f;
    else
      changed.template get<"modulation">().modulation.noise.scale = 1.0f;
    ComposedFrameWhiteBox::set_params(effect, changed);
    HS_EXPECT_FALSE(draw(2 + control * 3));
    HS_EXPECT_FALSE(draw(3 + control * 3));
  }
  ComposedFrameWhiteBox::set_params(effect, initial);
  HS_EXPECT_FALSE(draw(14));
  HS_EXPECT_TRUE(draw(15));
}

inline int run_kaleidoscope_melt_tests() {
  ModuleFixture fixture("kaleidoscope_melt");
  HS_RUN(test_kaleidoscope_melt_chain_equivalence);
  HS_RUN(test_kaleidoscope_melt_cache_controls);
  return fixture.result();
}

} // namespace kaleidoscope_melt_tests
} // namespace hs_test
