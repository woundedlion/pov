/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief ForkFest effect tests.
 */

#include "effects/ForkFest.h"
#include "tests/effects/fixture.h"

namespace hs_test::effects_tests {

/** @brief ForkFest renders lit frames on both flat and temporal surfaces. */
inline void test_fork_fest_renders_lit_frames() {
  for (bool flat : {false, true}) {
    reset_globals();
    const ScopedTemporalSampling sampling(!flat);
    pin_frame_clock(0);
    ForkFest<SMALL_W, SMALL_H> fx;
    fx.init();

    uint64_t total_energy = 0;
    for (int f = 0; f < 16; ++f) {
      pin_frame_clock(f);
      fx.draw_frame();
      fx.advance_display();
      total_energy += frame_energy<SMALL_W, SMALL_H>(fx);
    }
    HS_EXPECT_GT(total_energy, uint64_t{0});
    hs::clear_mock_time();
  }
}

/** @brief Structural and non-structural edits apply and remain renderable. */
inline void test_fork_fest_param_edits_and_color_modes() {
  reset_globals();
  const ScopedTemporalSampling sampling(true);
  pin_frame_clock(0);
  ForkFest<SMALL_W, SMALL_H> fx;
  fx.init();

  for (int f = 0; f < 6; ++f) {
    pin_frame_clock(f);
    fx.draw_frame();
    fx.advance_display();
  }

  for (int cm = 0; cm < 4; ++cm) {
    HS_EXPECT_EQ(fx.updateParameter("Color Mode", static_cast<float>(cm)),
                 ParamSetResult::APPLIED);
    pin_frame_clock(6 + cm);
    fx.draw_frame();
    fx.advance_display();
  }

  // Structural parameter update triggers commit_structural cleanly.
  HS_EXPECT_EQ(fx.updateParameter("Growth Mode", 2.0f),
               ParamSetResult::APPLIED);
  uint64_t burst_energy = 0;
  for (int f = 10; f < 18; ++f) {
    pin_frame_clock(f);
    fx.draw_frame();
    fx.advance_display();
    burst_energy += frame_energy<SMALL_W, SMALL_H>(fx);
  }
  HS_EXPECT_GT(burst_energy, uint64_t{0});
  hs::clear_mock_time();
}

} // namespace hs_test::effects_tests
