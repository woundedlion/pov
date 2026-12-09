/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file placed_ring_field.h
 * @brief Placed weave geometry, material and preset tests. */

#include <algorithm>
#include <array>
#include "effects/PlacedRingField.h"
#include "tests/composed_frame_fixture.h"
#include "tests/effects/fixture.h"

namespace hs_test::effects_tests {

struct PlacedRingFieldWhiteBox {
  template <int W, int H> static bool advance(PlacedRingField<W, H> &effect) {
    return effect.advance_preset();
  }

  template <int W, int H>
  static size_t displayed_preset(const PlacedRingField<W, H> &effect) {
    return effect.displayed_preset_index();
  }

  static void check_pulse_opacity() {
    using FX = PlacedRingField<96, 20>;
    constexpr Pixel pigment{1200, 24000, 38000};
    const auto shade = [&](float alpha) {
      return FX::shape_pulse(Color4(pigment, alpha), Fragment{});
    };
    HS_EXPECT_EQ(shade(0.1f).alpha, 0.0f);
    HS_EXPECT_GT(shade(0.4f).alpha, 0.05f);
    HS_EXPECT_LT(shade(0.4f).alpha, 0.25f);
    HS_EXPECT_NEAR(shade(0.95f).alpha, 0.95f, 1e-6f);
    HS_EXPECT_EQ(shade(0.95f).color.b, pigment.b);
  }

  static void check_medial_crossings() {
    using FX = PlacedRingField<96, 20>;
    constexpr float half_diagonal = 0.7071067811865475f;
    constexpr std::array<math::Vector, 12> crossings{{
        {0, half_diagonal, half_diagonal},
        {0, half_diagonal, -half_diagonal},
        {0, -half_diagonal, half_diagonal},
        {0, -half_diagonal, -half_diagonal},
        {half_diagonal, 0, half_diagonal},
        {half_diagonal, 0, -half_diagonal},
        {-half_diagonal, 0, half_diagonal},
        {-half_diagonal, 0, -half_diagonal},
        {half_diagonal, half_diagonal, 0},
        {half_diagonal, -half_diagonal, 0},
        {-half_diagonal, half_diagonal, 0},
        {-half_diagonal, -half_diagonal, 0},
    }};
    const auto nearest = [&](const math::Vector &p) {
      const auto closest =
          std::max_element(crossings.begin(), crossings.end(),
                           [&](const auto &a, const auto &b) {
                             return math::dot(a, p) < math::dot(b, p);
                           });
      return static_cast<size_t>(closest - crossings.begin());
    };
    std::array<int, crossings.size()> starts{};
    std::array<int, crossings.size()> ends{};
    HS_EXPECT_EQ(FX::WEAVE_EDGES, size_t{24});
    for (size_t edge = 0; edge < FX::WEAVE_EDGES; ++edge) {
      HS_CONTEXT("edge", edge);
      math::Vector a, b;
      FX::weave_endpoints(edge, 0.0f, a, b);
      const size_t from = nearest(a);
      const size_t to = nearest(b);
      HS_EXPECT_NEAR(math::dot(a, a), 1.0f, 1e-6f);
      HS_EXPECT_NEAR(math::dot(b, b), 1.0f, 1e-6f);
      HS_EXPECT_NEAR(math::dot(a, crossings[from]), 1.0f, 1e-6f);
      const float approach = math::dot(b, crossings[to]);
      HS_EXPECT_GT(approach, 0.95f);
      HS_EXPECT_LT(approach, 0.9999f);
      HS_EXPECT_NEAR(math::dot(crossings[from], crossings[to]), 0.5f, 1e-6f);
      ++starts[from];
      ++ends[to];
    }
    for (size_t i = 0; i < crossings.size(); ++i) {
      HS_CONTEXT("crossing", i);
      HS_EXPECT_EQ(starts[i], 2);
      HS_EXPECT_EQ(ends[i], 2);
    }
  }
};

template <int W, int H>
int placed_weave_lit_pixels(const PlacedRingField<W, H> &effect) {
  int lit = 0;
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x)
      lit += !is_black(effect.get_pixel(x, y));
  return lit;
}

inline void test_placed_ring_field_fade() {
  constexpr int W = 96, H = 20;
  reset_globals();
  const ScopedTemporalSampling sampling(true);
  PlacedRingField<W, H> effect;
  effect.init();
  effect.profile_select_preset(1);
  draw_pinned_frame(effect, 0);
  effect.setAnimationsPaused(false);
  HS_EXPECT_TRUE(PlacedRingFieldWhiteBox::advance(effect));
  for (int tick = 1; tick <= 121; ++tick) {
    draw_pinned_frame(effect, tick);
    HS_CONTEXT("fade frame", tick);
    HS_EXPECT_EQ(PlacedRingFieldWhiteBox::displayed_preset(effect),
                 tick < 120 ? 1u : 2u);
    if (tick >= 119)
      HS_EXPECT_EQ(placed_weave_lit_pixels(effect) == 0, tick == 120);
  }
}

inline void test_placed_ring_field_material_opacity() {
  reset_globals();
  const ScopedTemporalSampling sampling(false);
  PlacedRingField<96, 20> effect;
  effect.init();
  effect.profile_select_preset(0);
  draw_pinned_frame(effect, 0);
  HS_EXPECT_GT(placed_weave_lit_pixels(effect), 0);
  HS_EXPECT_EQ(effect.updateParameter("Opacity at Value 0", 0.0f),
               ParamSetResult::APPLIED);
  HS_EXPECT_EQ(effect.updateParameter("Opacity at Value 1", 0.0f),
               ParamSetResult::APPLIED);
  draw_pinned_frame(effect, 1);
  HS_EXPECT_EQ(placed_weave_lit_pixels(effect), 0);
}

inline void test_placed_ring_field_full_size() {
  constexpr int W = DEFAULT_W, H = DEFAULT_H;
  for (const bool temporal : {false, true}) {
    HS_CONTEXT("temporal", temporal);
    reset_globals();
    const ScopedTemporalSampling sampling(temporal);
    PlacedRingField<W, H> effect;
    effect.init();
    for (const size_t preset : {size_t{0}, size_t{1}}) {
      HS_CONTEXT("preset", preset);
      effect.profile_select_preset(preset);
      const auto before = effect.preparation_counts();
      draw_pinned_frame(effect, static_cast<int>(preset));
      const auto after = effect.preparation_counts();
      HS_EXPECT_GT(after.plot, before.plot);
      if (!temporal)
        HS_EXPECT_EQ(after.plot - before.plot, 1u);
      HS_EXPECT_EQ(after.field, before.field);
      HS_EXPECT_EQ(after.scan, before.scan);
      const int lit = placed_weave_lit_pixels(effect);
      HS_EXPECT_GT(lit, W / 4);
      HS_EXPECT_LT(lit, W * H / 4);
    }
  }
}

inline void test_placed_ring_field_presets_render() {
  constexpr int W = 96, H = 20;
  using FX = PlacedRingField<W, H>;
  for (size_t preset = 0; preset < FX::PRESET_IDS.size(); ++preset) {
    HS_CONTEXT("preset", preset);
    reset_globals();
    const ScopedTemporalSampling sampling(true);
    FX effect;
    effect.init();
    effect.profile_select_preset(preset);
    draw_pinned_frame(effect, 0);
    int colored = 0;
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x) {
        const Pixel p = effect.get_pixel(x, y);
        const auto [lo, hi] = std::minmax({p.r, p.g, p.b});
        colored += hi - lo > 512;
      }
    HS_EXPECT_GT(colored, 10);
    HS_EXPECT_LT(placed_weave_lit_pixels(effect), W * H / 2);
  }
}

} // namespace hs_test::effects_tests
