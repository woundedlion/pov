/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Color modulation and palette composition tests.
 */

#include "core/color/color.h"
#include "core/color/modulation.h"
#include "core/color/hue_rotation_lut.h"
#include "core/color/palette_lab_lut.h"
#include "tests/color_test_util.h"
#include "tests/pixel_test_util.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

namespace hs_test::color_tests {

// Generic mechanics, identities and palette composition tests.

/** @brief Mechanics preserve exact identities and straight-alpha masks. */
inline void test_color_modulation_mechanics() {
  const Color4 INPUT(Pixel(4000, 8000, 12000), .37f);
  for (float scalar : {-1.0f, 0.0f, 1.0f}) {
    for (auto kind : {ColorModulation::Mechanic::HUE_ROTATION,
                      ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT,
                      ColorModulation::Mechanic::OPACITY}) {
      const auto result = ColorModulation::apply(INPUT, scalar, {kind, 0.0f});
      HS_EXPECT_EQ(result.color, INPUT.color);
      HS_EXPECT_EQ(result.alpha, INPUT.alpha);
    }
    const auto masked = ColorModulation::Opacity::apply(INPUT, scalar, {1});
    HS_EXPECT_EQ(masked.color, INPUT.color);
    HS_EXPECT_EQ(masked.alpha, INPUT.alpha * .5f * (scalar + 1));
    HS_EXPECT_EQ(ColorModulation::HueRotation::apply(INPUT, scalar, {1}).color,
                 INPUT.color);
  }
  HS_EXPECT_EQ(
      ColorModulation::PositiveLightnessLift::apply(INPUT, -1, {1}).color,
      INPUT.color);
  HS_EXPECT_EQ(
      ColorModulation::PositiveLightnessLift::apply(INPUT, 0, {1}).color,
      INPUT.color);
}

/** @brief Reused hue nodes cover the current midpoint's direct gamut cells. */
inline void test_reused_midpoint_gamut_mask() {
  using Cache = PaletteRgbHueLutImpl<true>;
  constexpr int HUES = HueRotationLutView::HUE_STEPS;
  PaletteLabLut original;
  original.active = true;
  for (int row = 0; row < PaletteLabLut::TIMES; ++row)
    for (int value = 0; value < PaletteLabLut::VALUES; ++value)
      original.nodes[row * PaletteLabLut::VALUES + value] = {
          .5f, .07f + .003f * value, 0.0f};
  Cache first;
  first.bake(original);
  std::array<float, HUES> cosines, sines;
  hue_rotation_steps(cosines, sines);
  bool needs_new_cell = false;
  for (float shift : {-0.9f, 0.9f}) {
    PaletteLabLut current = original;
    for (auto &lab : current.nodes)
      lab.a += shift * Cache::MAX_REUSE_DELTA;
    Cache reused;
    reused.bake(current, &original, &first);
    HS_EXPECT_TRUE(reused.midpoint_active);
    HS_EXPECT_EQ(reused.nodes, first.nodes);
    HueRotationGamutMask expected;
    HueRotationGamutBuilder builder(&expected);
    for (int value = 0; value < PaletteLabLut::VALUES; ++value)
      for (int hue = 0; hue < HUES; ++hue)
        mark_hue_gamut_node(
            builder, value, hue, current.nodes[PaletteLabLut::VALUES + value],
            cosines[hue], sines[hue], first.nodes[value * HUES + hue]);
    for (size_t i = 0; i < expected.bits.size(); ++i) {
      const auto required = expected.bits[i];
      needs_new_cell |= (required & ~first.masks[0].bits[i]) != 0;
      HS_EXPECT_EQ(required & reused.masks[0].bits[i], required);
    }
  }
  HS_EXPECT_TRUE(needs_new_cell);
}

/** @brief Positive lift preserves hue and alpha at the expected lightness. */
inline void test_color_modulation_lift_accuracy() {
  const Color4 INPUT(Pixel(4000, 8000, 12000), .37f);
  const auto input_raised =
      ColorModulation::PositiveLightnessLift::apply(INPUT, .5f, {.8f});
  const auto input_rgb = pixel_to_linrgb(INPUT.color);
  const auto input_base =
      linear_rgb_to_oklab_fast(input_rgb.r, input_rgb.g, input_rgb.b);
  const auto input_output = pixel_to_linrgb(input_raised.color);
  const auto input_lab =
      linear_rgb_to_oklab_fast(input_output.r, input_output.g, input_output.b);
  HS_EXPECT_NEAR(input_lab.L, input_base.L + (1 - input_base.L) * .4f, .005f);
  HS_EXPECT_EQ(input_raised.alpha, INPUT.alpha);
  for (const Pixel color :
       {Pixel(65535, 0, 0), Pixel(0, 0, 0), Pixel(65535, 65535, 65535)}) {
    const Color4 source(color, .37f);
    const auto raised =
        ColorModulation::PositiveLightnessLift::apply(source, .5f, {.8f});
    const auto rgb = pixel_to_linrgb(source.color);
    const auto base = linear_rgb_to_oklab(rgb.r, rgb.g, rgb.b);
    const auto output = pixel_to_linrgb(raised.color);
    const auto lab = linear_rgb_to_oklab(output.r, output.g, output.b);
    HS_EXPECT_NEAR(lab.L, base.L + (1 - base.L) * .4f, .005f);
    if (color == Pixel(65535, 0, 0))
      HS_EXPECT_NEAR(
          wrap_hue_delta(atan2f(lab.b, lab.a) - atan2f(base.b, base.a)), 0,
          .02f);
    else {
      HS_EXPECT_NEAR(lab.a, 0, .001f);
      HS_EXPECT_NEAR(lab.b, 0, .001f);
    }
    HS_EXPECT_EQ(raised.alpha, source.alpha);
  }
}

/** @brief Hue rotation agrees with the OKLab rotation oracle. */
inline void test_color_modulation_hue_rotation_accuracy() {
  const Color4 INPUT(Pixel(4000, 8000, 12000), .37f);
  for (float amount : {-2.25f, -0.37f, 0.17f, 1.31f, 2.63f}) {
    const auto result = ColorModulation::HueRotation::apply(INPUT, 1, {amount});
    const auto input = pixel_to_linrgb(INPUT.color);
    const auto base = linear_rgb_to_oklab(input.r, input.g, input.b);
    const float angle = amount * 2.0f * math::PI_F;
    const OKLab expected{base.L, base.a * cosf(angle) - base.b * sinf(angle),
                         base.a * sinf(angle) + base.b * cosf(angle)};
    const auto rgb = pixel_to_linrgb(result.color);
    const auto lab = linear_rgb_to_oklab(rgb.r, rgb.g, rgb.b);
    HS_EXPECT_NEAR(lab.L, expected.L, .002f);
    HS_EXPECT_NEAR(lab.a, expected.a, .002f);
    HS_EXPECT_NEAR(lab.b, expected.b, .002f);
    HS_EXPECT_EQ(result.alpha, INPUT.alpha);
  }
}

/** @brief Whole-turn hue rotations preserve exact pixels and alpha. */
inline void test_color_modulation_whole_turn_identity() {
  for (const Pixel color :
       {Pixel(65535, 0, 0), Pixel(0, 0, 0), Pixel(65535, 65535, 65535)}) {
    const Color4 source(color, .37f);
    for (float turns : {-3.0f, -1.0f, 1.0f, 4.0f}) {
      const auto identity =
          ColorModulation::HueRotation::apply(source, 1, {turns});
      HS_EXPECT_EQ(identity.color, source.color);
      HS_EXPECT_EQ(identity.alpha, source.alpha);
    }
  }
}

/// Sample coordinate for a scalar test pattern.
struct PatternTestCoordinate {
  float scalar; ///< Pattern sample.
};
/** @brief Generic composition accepts a custom typed field and mechanic. */
inline void test_pattern_modulated_palette() {

  struct Field {
    using Coordinate = ::hs_test::color_tests::PatternTestCoordinate;
    struct Prepared {
      int *calls;
    };
    static float sample(const Coordinate &c, const Prepared &p) {
      ++*p.calls;
      return c.scalar;
    }
  };
  struct Mechanic {
    /// Stateless alpha multiplier.
    struct Prepared {};
    static Color4 apply(Color4 c, float scalar, const Prepared &) {
      c.alpha *= scalar;
      return c;
    }
  };
  SolidColorPalette source(Color4(Pixel(1234, 5678, 9012), .4f));
  int calls = 0;
  ColorModulation::PatternModulatedPalette<SolidColorPalette, Field, Mechanic>
      custom{&source, {&calls}, {}};
  auto result = custom.get(.21f, {.25f});
  HS_EXPECT_EQ(result.color, source.get(.21f).color);
  HS_EXPECT_EQ(result.alpha, .1f);
  HS_EXPECT_EQ(calls, 1);
  ColorModulation::PatternModulatedPalette<SolidColorPalette, Field,
                                           ColorModulation::Opacity>
      mask{&source, {&calls}, {0}};
  result = mask.get(.213f, {-1});
  HS_EXPECT_EQ(result.color, source.get(.213f).color);
  HS_EXPECT_EQ(result.alpha, .4f);
  HS_EXPECT_EQ(calls, 1);
}

/** @brief Out-of-range values sample the nearest hue-rotation table endpoint. */
inline void test_hue_rotation_lut_clamps_out_of_range_value() {
  static std::array<Pixel, 3 * HueRotationLutView::SIZE> storage;
  storage.fill(Pixel(0, 0, 65535));
  Pixel *const lut = storage.data() + HueRotationLutView::SIZE;
  for (int hue = 0; hue < HueRotationLutView::HUE_STEPS; ++hue) {
    lut[hue] = Pixel(65535, 0, 0);
    lut[(HueRotationLutView::VALUE_STEPS - 1) * HueRotationLutView::HUE_STEPS +
        hue] = Pixel(0, 65535, 0);
  }

  const HueRotationLutView view{lut, true};
  HS_EXPECT_EQ(sample_hue_rotation_lut(view, -0.5f, 0.25f), Pixel(65535, 0, 0));
  HS_EXPECT_EQ(sample_hue_rotation_lut(view, 1.5f, 0.25f), Pixel(0, 65535, 0));
  HS_EXPECT_EQ(sample_hue_rotation_lut(view, NAN, 0.25f), Pixel(0, 65535, 0));
  for (float amount : {-4.75f, -1e-7f, 3.5e8f, -3.5e8f, INFINITY, NAN})
    HS_EXPECT_EQ(sample_hue_rotation_lut(view, 0.0f, amount),
                 Pixel(65535, 0, 0));
}

/** @brief Unquantized hue-rotation samples match the integer lookup of the
 *  table they bind. */
inline void test_hue_rotation_linear_matches_integer_lookup() {
  constexpr int HUES = HueRotationLutView::HUE_STEPS;
  constexpr int VALUES = HueRotationLutView::VALUE_STEPS;
  // Integer lookup rounds each of its two lerp stages.
  constexpr float ROUNDING = 2.0f;
  static std::array<Pixel, HueRotationLutView::SIZE> base, linear;
  for (size_t i = 0; i < base.size(); ++i) {
    base[i] = Pixel(uint16_t(i * 25717u), uint16_t(i * 40503u + 911u),
                    uint16_t(i * 9973u + 30011u));
    linear[i] = Pixel(uint16_t(~base[i].g), base[i].b, uint16_t(~base[i].r));
  }
  const HueRotationLutView base_view{base.data(), true};
  const HueRotationLutView linear_view{linear.data(), true};
  const HueRotationLutView bound{base.data(), true, linear.data()};
  const auto expect_match = [&](const math::Vector &actual, const Pixel &want) {
    HS_EXPECT_NEAR(actual.x, float(want.r), ROUNDING);
    HS_EXPECT_NEAR(actual.y, float(want.g), ROUNDING);
    HS_EXPECT_NEAR(actual.z, float(want.b), ROUNDING);
  };
  for (int v = 0; v <= 4 * (VALUES - 1); ++v) {
    const HueRotationValueSample value(v / (4.0f * (VALUES - 1)));
    for (int h = -3; h <= 5 * HUES; ++h) {
      const float amount = h / (5.0f * HUES);
      expect_match(sample_hue_rotation_linear(base_view, value, amount),
                   sample_hue_rotation_lut(base_view, value, amount));
      expect_match(sample_hue_rotation_linear(bound, value, amount),
                   sample_hue_rotation_lut(linear_view, value, amount));
    }
  }
}

/** @brief Mechanic admission pins finite hue and unit-strength boundaries. */
inline void test_color_modulation_amount_domains() {
  using namespace ColorModulation;
  for (auto kind : {Mechanic::HUE_ROTATION, Mechanic::POSITIVE_LIGHTNESS_LIFT,
                    Mechanic::OPACITY}) {
    HS_EXPECT_TRUE(valid({kind, 0.0f}));
    HS_EXPECT_TRUE(valid({kind, 1.0f}));
    HS_EXPECT_FALSE(valid({kind, std::numeric_limits<float>::quiet_NaN()}));
    HS_EXPECT_FALSE(valid({kind, INFINITY}));
    HS_EXPECT_FALSE(valid({kind, -INFINITY}));
    if (kind == Mechanic::HUE_ROTATION) {
      HS_EXPECT_TRUE(valid({kind, -std::numeric_limits<float>::max()}));
      HS_EXPECT_TRUE(valid({kind, std::numeric_limits<float>::max()}));
    } else {
      HS_EXPECT_FALSE(valid({kind, std::nextafter(0.0f, -1.0f)}));
      HS_EXPECT_FALSE(valid({kind, std::nextafter(1.0f, 2.0f)}));
    }
  }
  HS_EXPECT_FALSE(valid({static_cast<Mechanic>(255), 0.0f}));
}

} // namespace hs_test::color_tests
