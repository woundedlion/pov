/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file four_stroke_stars.h
 * @brief Rendered motion cues and stationary geometry of the Fibonacci star field.
 */

#include "effects/FourStrokeStars.h"
#include "tests/effects/fixture.h"
#include <vector>

namespace hs_test::effects_tests {

/** @brief Test access to the projected motion cue. */
struct FourStrokeStarsWhiteBox {
  /** @brief The strip shift follows projected motion at the tangential speed. */
  static void test_screen_direction() {
    constexpr int W = 96, H = 20;
    reset_globals();
    for (float y : {-2.0f, 0.0f, 1.5f}) {
      const auto axis = math::Vector{1, y, 0.125f}.normalized();
      for (const auto arrow :
           {math::Y_AXIS, math::Z_AXIS, math::Vector{0, -1, 1}.normalized()}) {
        const auto tangent = arrow - axis * math::dot(axis, arrow);
        const auto step = tangent * 0.005f;
        const auto a = math::vector_to_pixel<W, H>((axis - step).normalized());
        const auto b = math::vector_to_pixel<W, H>((axis + step).normalized());
        const float dx = b.x - a.x, dy = b.y - a.y;
        const float scale = tangent.length() / std::hypot(dx, dy);
        const auto shift = FourStrokeStars<W, H>::screen_direction(
            axis, arrow, math::DisplayGeometry<H>::RADIANS_PER_ROW);
        HS_EXPECT_NEAR(shift.x, dx * scale, 0.02f);
        HS_EXPECT_NEAR(shift.y, dy * scale, 0.02f);
        HS_EXPECT_NEAR(std::hypot(shift.x, shift.y), tangent.length(), 1e-5f);
      }
    }
  }
};

/** @brief Direction and presentation time change shading on a fixed footprint. */
inline void test_four_stroke_stars_fixed_geometry() {
  constexpr int W = 96, H = 20;
  using Frame = std::vector<Pixel>;
  struct RenderOptions {
    float strength = 1.0f;
    bool reverse = false;
    uint64_t final_time = 0;
    int width = 1;
    bool black_background = false;
    bool reference = true;
  };
  const auto render = [](RenderOptions options) {
    reset_globals();
    FourStrokeStars<W, H> effect;
    effect.init();
    HS_EXPECT_EQ(effect.updateParameter("Strength", options.strength),
                 ParamSetResult::APPLIED);
    HS_EXPECT_EQ(effect.updateParameter("Edge Width", options.width),
                 ParamSetResult::APPLIED);
    if (!options.reference)
      HS_EXPECT_EQ(effect.updateParameter("Reference Polarity", false),
                   ParamSetResult::APPLIED);
    if (options.reverse)
      HS_EXPECT_EQ(effect.updateParameter("Reverse Direction", true),
                   ParamSetResult::APPLIED);
    if (options.black_background)
      HS_EXPECT_EQ(effect.updateParameter("Black Background", true),
                   ParamSetResult::APPLIED);
    std::vector<Frame> frames(7);
    for (size_t i = 0; i < frames.size(); ++i) {
      const uint64_t time = i + 1 == frames.size() ? options.final_time : 0;
      effect.set_presentation_interval({time, time});
      effect.draw_frame();
      effect.advance_display();
      capture_frame<W, H>(effect, frames[i]);
    }
    return frames;
  };

  const auto stationary = render({.strength = 0.0f});
  int occupied = 0;
  for (const auto &pixel : stationary.front())
    occupied += !(pixel == FourStroke::GRAY);
  HS_EXPECT_GT(occupied, 20);
  HS_EXPECT_LT(occupied, W * H / 2);
  for (const auto &frame : stationary)
    HS_EXPECT_TRUE(frame == stationary.front());

  const auto forward = render({});
  const auto reverse = render({.reverse = true});
  const auto beat =
      render({.reverse = true, .final_time = FourStroke::BEAT_US});
  HS_EXPECT_TRUE(forward.front() != forward.back());
  HS_EXPECT_TRUE(forward.back() != reverse.back());
  const auto directional = render({.reference = false});
  const auto reversed = render({.reverse = true, .reference = false});
  HS_EXPECT_TRUE(directional.back() != reversed.back());
  HS_EXPECT_TRUE(reverse.back() != beat.back());
  const auto wide =
      render({.reverse = true, .final_time = FourStroke::BEAT_US, .width = 2});
  HS_EXPECT_TRUE(wide.back() != beat.back());
  const auto black = render({.reverse = true,
                             .final_time = FourStroke::BEAT_US,
                             .black_background = true});
  HS_EXPECT_TRUE(black.front() != black.back());
  const Pixel first_fill = FourStroke::colors(0).fill;
  const Pixel second_fill = FourStroke::colors(FourStroke::BEAT_US).fill;
  const Pixel black_background(0, 0, 0);
  int center_pixels = 0;
  for (size_t i = 0; i < forward.back().size(); ++i) {
    if (forward.back()[i] == first_fill && reverse.back()[i] == first_fill &&
        beat.back()[i] == second_fill && wide.back()[i] == second_fill)
      ++center_pixels;
  }
  HS_EXPECT_GT(center_pixels, 10);
  for (size_t i = 0; i < forward.front().size(); ++i) {
    if (beat.back()[i] == second_fill)
      HS_EXPECT_TRUE(black.back()[i] == second_fill);
    if (beat.back()[i] == FourStroke::GRAY)
      HS_EXPECT_TRUE(black.back()[i] == black_background);
    if (forward.front()[i] == FourStroke::GRAY) {
      HS_EXPECT_TRUE(forward[1][i] == FourStroke::GRAY);
      HS_EXPECT_TRUE(reverse.back()[i] == FourStroke::GRAY);
      HS_EXPECT_TRUE(beat.back()[i] == FourStroke::GRAY);
    }
  }
}

/** @brief A skipped display window advances the same global orientation. */
inline void test_four_stroke_stars_skipped_window() {
  constexpr int W = 96, H = 20;
  const auto render = [](bool skip_middle) {
    reset_globals();
    FourStrokeStars<W, H> effect;
    effect.init();
    for (uint32_t frame = 1; frame <= 3; ++frame) {
      if (skip_middle && frame == 2)
        continue;
      effect.set_scheduled_frame(frame);
      effect.set_presentation_interval({62500u * (frame - 1), 62500u * frame});
      effect.draw_frame();
      effect.advance_display();
    }
    std::vector<Pixel> pixels;
    capture_frame<W, H>(effect, pixels);
    return pixels;
  };
  HS_EXPECT_TRUE(render(false) == render(true));
}

} // namespace hs_test::effects_tests
