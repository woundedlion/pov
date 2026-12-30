/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Generative-palette recipe and roster tests.
 */

#include "core/color/color.h"
#include "core/color/generative_palette.h"
#include "core/memory.h"
#include "effects/common/palette_recipes.h"
#include "tests/color_test_util.h"
#include "tests/pixel_test_util.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

namespace hs_test::color_tests {

/// Harmony values exercised by the recipe tests.
inline constexpr PaletteHarmony ALL_PALETTE_HARMONIES[] = {
    PaletteHarmony::MONOCHROMATIC,
    PaletteHarmony::ANALOGOUS,
    PaletteHarmony::ACCENTED_ANALOGOUS,
    PaletteHarmony::COMPLEMENTARY,
    PaletteHarmony::SPLIT_COMPLEMENTARY,
    PaletteHarmony::TRIADIC,
    PaletteHarmony::TETRADIC,
    PaletteHarmony::SQUARE};
/// Domain values exercised by the recipe tests.
inline constexpr PaletteDomain ALL_PALETTE_DOMAINS[] = {
    PaletteDomain::STRAIGHT, PaletteDomain::MIRROR, PaletteDomain::VIGNETTE,
    PaletteDomain::FALLOFF, PaletteDomain::LOOP};
/// Lightness curves exercised by the profile tests.
inline constexpr AxisCurve PROFILE_LIGHTNESS_CURVES[] = {
    AxisCurve::CONSTANT, AxisCurve::ASCENDING, AxisCurve::DESCENDING,
    AxisCurve::BELL, AxisCurve::CUP};
/// Palette stops sampled per recipe, at t = i / (count - 1).
inline constexpr int PALETTE_STOP_COUNT = 9;

/** @brief Palette coordinate of stop @p i. @param i Stop index. @return t. */
inline float palette_stop(int i) {
  return static_cast<float>(i) / (PALETTE_STOP_COUNT - 1);
}

/**
 * @brief OKLab of a 16-bit linear color.
 * @param rgb Channels in 16-bit units, as floats so callers can step them.
 * @return The color in OKLab.
 */
inline OKLab linear16_to_oklab(const float (&rgb)[3]) {
  return linear_rgb_to_oklab(rgb[0] * Q16_TO_UNIT, rgb[1] * Q16_TO_UNIT,
                             rgb[2] * Q16_TO_UNIT);
}

/**
 * @brief Bounds the hue error of an unclipped color quantized to @p pixel.
 * @param pixel 16-bit linear color.
 * @return Sum over channels of the hue change one LSB causes.
 * @details One LSB covers the half-LSB rounding to 16 bits plus the float32
 * conversion error on either side of it.
 */
inline float quantized_hue_error(const Pixel &pixel) {
  const float rgb[3] = {float(pixel.r), float(pixel.g), float(pixel.b)};
  const OKLab lab = linear16_to_oklab(rgb);
  const float hue = atan2f(lab.b, lab.a);
  float bound = 0.0f;
  for (int channel = 0; channel < 3; ++channel) {
    float worst = 0.0f;
    for (const float step : {-1.0f, 1.0f}) {
      float shifted[3] = {rgb[0], rgb[1], rgb[2]};
      shifted[channel] += step;
      if (shifted[channel] < 0.0f || shifted[channel] > 65535.0f)
        continue;
      const OKLab moved = linear16_to_oklab(shifted);
      worst =
          fmaxf(worst, fabsf(wrap_hue_delta(atan2f(moved.b, moved.a) - hue)));
    }
    bound += worst;
  }
  return bound;
}

/** @brief Compiling one recipe twice yields identical colors. */
inline void test_generative_palette_compiles_deterministically() {
  for (const PaletteHarmony harmony : ALL_PALETTE_HARMONIES) {
    for (const PaletteDomain domain : ALL_PALETTE_DOMAINS) {
      HS_CONTEXT("harmony, domain", static_cast<int>(harmony),
                 static_cast<int>(domain));
      int mismatched = 0;
      for (uint32_t seed = 0; seed < 256; seed += 37) {
        const PaletteRecipe recipe = PaletteRecipes::profile(
            domain, harmony, AxisCurve::BELL, PaletteRecipes::hue_turns(seed));
        const GenerativePalette first(recipe);
        const GenerativePalette second(recipe);
        for (int i = 0; i < PALETTE_STOP_COUNT; ++i) {
          const Pixel a = first.get(palette_stop(i)).color;
          const Pixel b = second.get(palette_stop(i)).color;
          mismatched += a.r != b.r || a.g != b.g || a.b != b.b;
        }
      }
      HS_EXPECT_EQ(mismatched, 0);
    }
  }
}

/** @brief TRIADIC keys render a third of a turn apart in OKLab hue. */
inline void test_generative_palette_triadic_keys_are_a_third_turn_apart() {
  constexpr float THIRD_TURN = 2.0f * math::PI_F / 3.0f;
  // get() reaches a key through the COSINE ease, built on `math::fast_cosf`.
  const float ease_error =
      THIRD_TURN * fmaxf(fabsf(0.5f - 0.5f * math::fast_cosf(0.0f)),
                         fabsf(0.5f + 0.5f * math::fast_cosf(math::PI_F)));
  for (const HueDirection direction :
       {HueDirection::SHORTEST, HueDirection::CLOCKWISE,
        HueDirection::COUNTERCLOCKWISE}) {
    for (const float chroma : {0.3f, PALETTE_DEFAULT_CHROMA, 1.0f}) {
      for (uint32_t seed = 0; seed < 256; seed += 7) {
        HS_CONTEXT("direction, seed", static_cast<int>(direction), seed);
        PaletteRecipe recipe = PaletteRecipes::profile(
            PaletteDomain::STRAIGHT, PaletteHarmony::TRIADIC, AxisCurve::BELL,
            PaletteRecipes::hue_turns(seed), chroma);
        recipe.hue.direction = direction;
        const GenerativePalette palette(recipe);
        const Pixel keys[3] = {palette.get(0.0f).color, palette.get(0.5f).color,
                               palette.get(1.0f).color};
        for (int i = 0; i < 3; ++i) {
          const Pixel &from = keys[i];
          const Pixel &to = keys[(i + 1) % 3];
          HS_EXPECT_NEAR(fabsf(wrap_hue_delta(pixel_to_oklch(to).h -
                                              pixel_to_oklch(from).h)),
                         THIRD_TURN,
                         quantized_hue_error(from) + quantized_hue_error(to) +
                             2.0f * ease_error);
        }
      }
    }
  }
}

/** @brief A BELL lightness ramp rises to its peak at t = 0.5, then falls. */
inline void test_generative_palette_bell_lightness_peaks_mid_ramp() {
  static_assert(PALETTE_STOP_COUNT % 2 == 1, "needs a stop at t = 0.5");
  constexpr int MID = PALETTE_STOP_COUNT / 2;
  for (const PaletteHarmony harmony : ALL_PALETTE_HARMONIES) {
    for (uint32_t seed = 0; seed < 256; seed += 37) {
      HS_CONTEXT("harmony, seed", static_cast<int>(harmony), seed);
      const GenerativePalette palette(PaletteRecipes::profile(
          PaletteDomain::STRAIGHT, harmony, AxisCurve::BELL,
          PaletteRecipes::hue_turns(seed)));
      float lightness[PALETTE_STOP_COUNT];
      for (int i = 0; i < PALETTE_STOP_COUNT; ++i) {
        const Pixel p = palette.get(palette_stop(i)).color;
        lightness[i] = pixel_to_oklch(p).L;
      }
      for (int i = 1; i <= MID; ++i)
        HS_EXPECT_GT(lightness[i], lightness[i - 1]);
      for (int i = MID + 1; i < PALETTE_STOP_COUNT; ++i)
        HS_EXPECT_LT(lightness[i], lightness[i - 1]);
    }
  }
}

/** @brief Profile recipes put every stop inside sRGB without clipping. */
inline void test_generative_palette_profiles_stay_in_gamut() {
  for (const PaletteHarmony harmony : ALL_PALETTE_HARMONIES) {
    for (const PaletteDomain domain : ALL_PALETTE_DOMAINS) {
      for (const AxisCurve curve : PROFILE_LIGHTNESS_CURVES) {
        HS_CONTEXT("harmony, domain", static_cast<int>(harmony),
                   static_cast<int>(domain));
        HS_CONTEXT("lightness curve", static_cast<int>(curve));
        int clipped = 0;
        for (const float chroma : {PALETTE_DEFAULT_CHROMA, 1.0f}) {
          for (uint32_t seed = 0; seed < 256; seed += 37) {
            const GenerativePalette palette(PaletteRecipes::profile(
                domain, harmony, curve, PaletteRecipes::hue_turns(seed),
                chroma));
            for (int i = 0; i < PALETTE_STOP_COUNT; ++i)
              clipped += palette.diagnose(palette_stop(i)).fallback_mapped;
          }
        }
        HS_EXPECT_EQ(clipped, 0);
      }
    }
  }
}

/** @brief Effect recipe entries carry unique names and resolve to valid
 *  generated palettes. */
inline void test_effect_palette_recipe_roster() {
  namespace R = EffectPaletteRecipes;
  const auto presets = R::presets();
  HS_EXPECT_GT(presets.size(), size_t{0});
  for (size_t i = 0; i < presets.size(); ++i) {
    HS_CONTEXT("preset", i);
    HS_EXPECT_TRUE(presets[i].name != nullptr && presets[i].name[0] != '\0');
    for (size_t j = i + 1; j < presets.size(); ++j)
      if (presets[i].name && presets[j].name)
        HS_EXPECT_TRUE(std::string_view(presets[i].name) !=
                       std::string_view(presets[j].name));
    GenerativePalette palette;
    PaletteRecipe canonical;
    PaletteCompileStatus status;
    HS_EXPECT_TRUE(GenerativePalette::try_compile(presets[i].recipe, palette,
                                                  canonical, status));
    HS_EXPECT_EQ(status.code, PaletteCompileCode::OK);
    HS_EXPECT_EQ(status.adjustments.clamped_fields, 0u);
    HS_EXPECT_EQ(status.adjustments.wrapped_fields, 0u);
  }
}

/** @brief Rejected recipes report the offending field and preserve both outputs. */
inline void test_generative_palette_recipe_rejections() {
  using Code = PaletteCompileCode;
  using Field = PaletteRecipeField;
  struct Rejection {
    void (*invalidate)(PaletteRecipe &);
    Code code;
    Field field;
  };
  constexpr float NAN_VALUE = std::numeric_limits<float>::quiet_NaN();
  constexpr Rejection CASES[] = {
      {[](PaletteRecipe &r) { ++r.schema_version; }, Code::INVALID_SCHEMA,
       Field::SCHEMA_VERSION},
      {[](PaletteRecipe &r) {
         r.domain = PaletteDomain::LOOP;
         r.hue.mode = HueMode::SWEEP;
         r.hue.sweep_turns = 1.4f;
       },
       Code::NON_INTEGER_LOOP_SWEEP, Field::SWEEP_TURNS},
      {[](PaletteRecipe &r) {
         r.domain = PaletteDomain::FALLOFF;
         r.falloff_start = 2.0f / 3.0f;
       },
       Code::INVALID_FALLOFF_START, Field::FALLOFF_START},
      {[](PaletteRecipe &r) {
         r.domain = PaletteDomain::FALLOFF;
         r.falloff_start = 1.0f;
       },
       Code::INVALID_FALLOFF_START, Field::FALLOFF_START},
      {[](PaletteRecipe &r) {
         r.hue.mode = HueMode::SWEEP;
         r.hue.sweep_turns = 17.0f;
       },
       Code::HUE_LIMIT, Field::SWEEP_TURNS},
      {[](PaletteRecipe &r) {
         r.hue.base_turns = 1.25f;
         r.input.span = 2.0f;
         r.hue.mode = HueMode::SWEEP;
         r.hue.sweep_turns = 17.0f;
       },
       Code::HUE_LIMIT, Field::SWEEP_TURNS},
      {[](PaletteRecipe &r) {
         r.hue.mode = HueMode::CUSTOM;
         r.hue.custom_turns[0] = 5000.0f;
       },
       Code::HUE_LIMIT, Field::CUSTOM_TURNS_0},
      {[](PaletteRecipe &r) {
         r.hue.mode = HueMode::CUSTOM;
         r.hue.custom_turns = {0, 17, 17};
       },
       Code::HUE_LIMIT, Field::CUSTOM_TURNS_1},
      {[](PaletteRecipe &r) { r.hue.base_turns = NAN_VALUE; }, Code::NON_FINITE,
       Field::BASE_TURNS},
      {[](PaletteRecipe &r) { r.hue.spread_turns = NAN_VALUE; },
       Code::NON_FINITE, Field::SPREAD_TURNS},
      {[](PaletteRecipe &r) {
         r.hue.mode = HueMode::SWEEP;
         r.hue.sweep_turns = NAN_VALUE;
       },
       Code::NON_FINITE, Field::SWEEP_TURNS},
      {[](PaletteRecipe &r) {
         r.hue.mode = HueMode::CUSTOM;
         r.hue.custom_turns[2] = NAN_VALUE;
       },
       Code::NON_FINITE, Field::CUSTOM_TURNS_2},
      {[](PaletteRecipe &r) {
         r.lightness.range = -0.2f;
         r.lightness.center = NAN_VALUE;
       },
       Code::NON_FINITE, Field::LIGHTNESS_CENTER},
      {[](PaletteRecipe &r) {
         r.lightness.curve = AxisCurve::ASCENDING;
         r.lightness.range = NAN_VALUE;
       },
       Code::NON_FINITE, Field::LIGHTNESS_RANGE},
      {[](PaletteRecipe &r) {
         r.lightness.curve = AxisCurve::CUSTOM;
         r.lightness.custom[2] = NAN_VALUE;
       },
       Code::NON_FINITE, Field::LIGHTNESS_CUSTOM_2},
      {[](PaletteRecipe &r) { r.chroma.axis.center = NAN_VALUE; },
       Code::NON_FINITE, Field::CHROMA_CENTER},
      {[](PaletteRecipe &r) {
         r.chroma.axis.curve = AxisCurve::ASCENDING;
         r.chroma.axis.range = NAN_VALUE;
       },
       Code::NON_FINITE, Field::CHROMA_RANGE},
      {[](PaletteRecipe &r) {
         r.chroma.axis.curve = AxisCurve::CUSTOM;
         r.chroma.axis.custom[2] = NAN_VALUE;
       },
       Code::NON_FINITE, Field::CHROMA_CUSTOM_2},
      {[](PaletteRecipe &r) { r.chroma.headroom = NAN_VALUE; },
       Code::NON_FINITE, Field::CHROMA_HEADROOM},
      {[](PaletteRecipe &r) {
         r.domain = PaletteDomain::FALLOFF;
         r.falloff_start = NAN_VALUE;
       },
       Code::NON_FINITE, Field::FALLOFF_START},
      {[](PaletteRecipe &r) { r.input.offset = NAN_VALUE; }, Code::NON_FINITE,
       Field::INPUT_OFFSET},
      {[](PaletteRecipe &r) { r.input.span = NAN_VALUE; }, Code::NON_FINITE,
       Field::INPUT_SPAN},
  };

  PaletteRecipe seed;
  seed.hue.base_turns = 0.37f;
  for (const auto &test : CASES) {
    HS_CONTEXT("field", static_cast<int>(test.field));
    PaletteRecipe input;
    test.invalidate(input);
    GenerativePalette output(seed);
    PaletteRecipe canonical = seed;
    const auto before = output.snapshot();
    PaletteCompileStatus status;
    HS_EXPECT_FALSE(
        GenerativePalette::try_compile(input, output, canonical, status));
    HS_EXPECT_EQ(status.code, test.code);
    HS_EXPECT_EQ(status.field, test.field);
    HS_EXPECT_EQ(status.adjustments.wrapped_fields, 0u);
    HS_EXPECT_EQ(status.adjustments.clamped_fields, 0u);
    HS_EXPECT_EQ(status.adjustments.canonicalized_fields, 0u);
    HS_EXPECT_TRUE(canonical == seed);
    const auto after = output.snapshot();
    HS_EXPECT_EQ(std::memcmp(&before, &after, sizeof(before)), 0);
  }
}

/** @brief Compilation reports wrapped, clamped and canonicalized fields. */
inline void test_generative_palette_recipe_validation() {
  PaletteRecipe input;
  input.hue.base_turns = 1.25f;
  input.hue.spread_turns = 0.5f;
  input.lightness.range = -0.2f;
  input.falloff_start = 0.75f;
  input.input.offset = 0.8f;
  input.input.span = 0.5f;

  GenerativePalette output;
  PaletteRecipe canonical;
  PaletteCompileStatus status;
  HS_EXPECT_TRUE(
      GenerativePalette::try_compile(input, output, canonical, status));
  HS_EXPECT_EQ(status.code, PaletteCompileCode::OK);
  HS_EXPECT_NEAR(canonical.hue.base_turns, 0.25f, 1e-6f);
  HS_EXPECT_NEAR(canonical.hue.spread_turns, 0.25f, 1e-6f);
  HS_EXPECT_NEAR(canonical.lightness.range, 0.0f, 1e-6f);
  HS_EXPECT_NEAR(canonical.falloff_start, 0.90f, 1e-6f);
  HS_EXPECT_NEAR(canonical.input.offset, 0.8f, 1e-6f);
  HS_EXPECT_NEAR(canonical.input.span, 0.2f, 1e-6f);
  using Field = PaletteRecipeField;
  const auto bit = [](Field field) {
    return uint64_t{1} << static_cast<uint8_t>(field);
  };
  HS_EXPECT_EQ(status.adjustments.wrapped_fields, bit(Field::BASE_TURNS));
  HS_EXPECT_EQ(status.adjustments.clamped_fields,
               bit(Field::SPREAD_TURNS) | bit(Field::INPUT_SPAN));
  HS_EXPECT_EQ(status.adjustments.canonicalized_fields,
               bit(Field::LIGHTNESS_RANGE) | bit(Field::FALLOFF_START));

  {
    PaletteRecipe axes;
    axes.lightness.curve = axes.chroma.axis.curve = AxisCurve::ASCENDING;
    GenerativePalette compiled;
    PaletteRecipe clamped;
    const auto check_clamp = [&](Field field, auto member) {
      HS_CONTEXT("field", static_cast<int>(field));
      auto recipe = axes;
      member(recipe) = -0.2f;
      HS_EXPECT_TRUE(
          GenerativePalette::try_compile(recipe, compiled, clamped, status));
      HS_EXPECT_EQ(status.adjustments.clamped_fields, bit(field));
      HS_EXPECT_EQ(member(clamped), 0.0f);
    };
    check_clamp(Field::LIGHTNESS_CENTER,
                [](PaletteRecipe &r) -> float & { return r.lightness.center; });
    check_clamp(Field::LIGHTNESS_RANGE,
                [](PaletteRecipe &r) -> float & { return r.lightness.range; });
    check_clamp(Field::CHROMA_CENTER, [](PaletteRecipe &r) -> float & {
      return r.chroma.axis.center;
    });
    check_clamp(Field::CHROMA_RANGE, [](PaletteRecipe &r) -> float & {
      return r.chroma.axis.range;
    });
    check_clamp(Field::INPUT_OFFSET,
                [](PaletteRecipe &r) -> float & { return r.input.offset; });
    check_clamp(Field::CHROMA_HEADROOM,
                [](PaletteRecipe &r) -> float & { return r.chroma.headroom; });
    axes.lightness.curve = axes.chroma.axis.curve = AxisCurve::CUSTOM;
    check_clamp(Field::LIGHTNESS_CUSTOM_0, [](PaletteRecipe &r) -> float & {
      return r.lightness.custom[0];
    });
    check_clamp(Field::CHROMA_CUSTOM_0, [](PaletteRecipe &r) -> float & {
      return r.chroma.axis.custom[0];
    });
  }

  {
    PaletteRecipe loop;
    loop.domain = PaletteDomain::LOOP;
    loop.hue.mode = HueMode::SWEEP;
    loop.hue.sweep_turns = 1.0f + 5e-7f;
    GenerativePalette compiled;
    PaletteRecipe snapped;
    PaletteCompileStatus adjusted;
    HS_EXPECT_TRUE(
        GenerativePalette::try_compile(loop, compiled, snapped, adjusted));
    HS_EXPECT_EQ(snapped.hue.sweep_turns, 1.0f);
    HS_EXPECT_TRUE((adjusted.adjustments.canonicalized_fields &
                    bit(Field::SWEEP_TURNS)) != 0);
  }
}

/** @brief Harmony determines the compiled key count. */
inline void test_generative_palette_harmony_key_counts() {
  GenerativePalette output;
  PaletteRecipe canonical;
  PaletteCompileStatus status;
  struct RelationshipCount {
    PaletteHarmony harmony;
    uint8_t count;
  };
  constexpr RelationshipCount RELATIONSHIPS[] = {
      {PaletteHarmony::MONOCHROMATIC, 2},
      {PaletteHarmony::ANALOGOUS, 3},
      {PaletteHarmony::ACCENTED_ANALOGOUS, 4},
      {PaletteHarmony::COMPLEMENTARY, 2},
      {PaletteHarmony::SPLIT_COMPLEMENTARY, 3},
      {PaletteHarmony::TRIADIC, 3},
      {PaletteHarmony::TETRADIC, 4},
      {PaletteHarmony::SQUARE, 4},
  };
  for (const auto relationship : RELATIONSHIPS) {
    PaletteRecipe derived;
    derived.hue.harmony = relationship.harmony;
    HS_EXPECT_TRUE(
        GenerativePalette::try_compile(derived, output, canonical, status));
    HS_EXPECT_EQ(output.palette_key_count(), relationship.count);
  }
}

/** @brief Generative palette canonical ignores inactive fields. */
inline void test_generative_palette_canonical_ignores_inactive_fields() {
  PaletteRecipe first;
  first.hue.mode = HueMode::HARMONY;
  first.hue.harmony = PaletteHarmony::TRIADIC;
  first.lightness.curve = AxisCurve::CONSTANT;
  first.chroma.axis.curve = AxisCurve::CONSTANT;

  PaletteRecipe second = first;
  second.hue.spread_turns = std::numeric_limits<float>::quiet_NaN();
  second.hue.custom_turns.fill(std::numeric_limits<float>::quiet_NaN());
  second.lightness.custom.fill(std::numeric_limits<float>::quiet_NaN());
  second.chroma.axis.custom.fill(std::numeric_limits<float>::quiet_NaN());
  second.falloff_start = std::numeric_limits<float>::quiet_NaN();
  second.lightness.range = std::numeric_limits<float>::quiet_NaN();
  second.chroma.axis.range = std::numeric_limits<float>::quiet_NaN();

  GenerativePalette first_palette;
  GenerativePalette second_palette;
  PaletteRecipe first_canonical;
  PaletteRecipe second_canonical;
  PaletteCompileStatus status;
  HS_EXPECT_TRUE(GenerativePalette::try_compile(first, first_palette,
                                                first_canonical, status));
  HS_EXPECT_TRUE(GenerativePalette::try_compile(second, second_palette,
                                                second_canonical, status));
  HS_EXPECT_TRUE(first_canonical == second_canonical);
  const auto first_snapshot = first_palette.snapshot();
  const auto second_snapshot = second_palette.snapshot();
  HS_EXPECT_EQ(
      std::memcmp(&first_snapshot, &second_snapshot, sizeof(first_snapshot)),
      0);
}

/** @brief Palette sampling honors the configured input window. */
inline void test_generative_palette_input_window() {
  PaletteRecipe recipe =
      PaletteRecipes::profile(PaletteDomain::STRAIGHT, PaletteHarmony::TRIADIC,
                              AxisCurve::CONSTANT, 0.17f, 0.86f);
  const GenerativePalette full(recipe);

  recipe.input.offset = 0.2f;
  recipe.input.span = 0.4f;
  const GenerativePalette windowed(recipe);
  HS_EXPECT_NEAR(windowed.palette_input_offset(), 0.2f, 1e-6f);
  HS_EXPECT_NEAR(windowed.palette_input_span(), 0.4f, 1e-6f);
  for (int i = 0; i <= 16; ++i) {
    const float t = i / 16.0f;
    const Pixel actual = windowed.get(t).color;
    const Pixel expected = full.get(0.2f + 0.4f * t).color;
    HS_EXPECT_EQ(actual, expected);
  }

  recipe.lightness.curve = AxisCurve::ASCENDING;
  recipe.lightness.center = 0.5f;
  recipe.lightness.range = 0.6f;
  PaletteRecipe full_envelope_recipe = recipe;
  full_envelope_recipe.input.offset = 0.0f;
  full_envelope_recipe.input.span = 1.0f;
  const GenerativePalette full_envelope(full_envelope_recipe);
  const GenerativePalette windowed_envelope(recipe);
  HS_EXPECT_NEAR(windowed_envelope.diagnose(0.0f).L,
                 full_envelope.diagnose(0.2f).L, 1e-5f);
  HS_EXPECT_NEAR(windowed_envelope.diagnose(1.0f).L,
                 full_envelope.diagnose(0.6f).L, 1e-5f);
  HS_EXPECT_NEAR(windowed_envelope.diagnose(0.0f).h_path,
                 full.diagnose(0.2f).h_path, 1e-5f);
  HS_EXPECT_NEAR(windowed_envelope.diagnose(1.0f).h_path,
                 full.diagnose(0.6f).h_path, 1e-5f);

  recipe.domain = PaletteDomain::MIRROR;
  const GenerativePalette cropped_mirror(recipe);
  HS_EXPECT_TRUE(cropped_mirror.mirrors_domain());
  for (int i = 0; i <= 16; ++i) {
    const Pixel left = cropped_mirror.get(i / 32.0f).color;
    const Pixel right = cropped_mirror.get(1.0f - i / 32.0f).color;
    HS_EXPECT_EQ(left, right);
  }
  const Pixel window_end = windowed_envelope.get(1.0f).color;
  const Pixel mirror_middle = cropped_mirror.get(0.5f).color;
  HS_EXPECT_EQ(mirror_middle, window_end);

  recipe.domain = PaletteDomain::VIGNETTE;
  const GenerativePalette cropped_vignette(recipe);
  HS_EXPECT_EQ(cropped_vignette.get(0.0f).color, Pixel(0, 0, 0));
  HS_EXPECT_EQ(cropped_vignette.get(1.0f).color, Pixel(0, 0, 0));
  const Pixel window_middle = windowed_envelope.get(0.5f).color;
  const Pixel vignette_middle = cropped_vignette.get(0.5f).color;
  HS_EXPECT_EQ(vignette_middle, window_middle);

  recipe.domain = PaletteDomain::FALLOFF;
  const GenerativePalette cropped_falloff(recipe);
  HS_EXPECT_EQ(cropped_falloff.get(1.0f).color, Pixel(0, 0, 0));
  const Pixel falloff_color_end = cropped_falloff.get(2.0f / 3.0f).color;
  HS_EXPECT_EQ(falloff_color_end, window_end);

  recipe.domain = PaletteDomain::LOOP;
  const GenerativePalette cropped_loop(recipe);
  HS_EXPECT_TRUE(cropped_loop.loops_domain());
  const Pixel loop_first = cropped_loop.get(0.0f).color;
  const Pixel loop_last = cropped_loop.get(1.0f).color;
  HS_EXPECT_EQ(loop_first, loop_last);
  const Pixel loop_color_end = cropped_loop.get(2.0f / 3.0f).color;
  HS_EXPECT_EQ(loop_color_end, window_end);

  recipe.color_path = ColorPath::OKLAB_CARTESIAN;
  recipe.easing = SegmentEase::LINEAR;
  recipe.input.offset = 0.25f;
  recipe.input.span = 0.5f;
  recipe.lightness.curve = AxisCurve::CONSTANT;
  recipe.lightness.center = 0.6f;
  recipe.chroma.axis.curve = AxisCurve::CONSTANT;
  recipe.chroma.axis.center = 0.04f;
  recipe.chroma.basis = ChromaBasis::ABSOLUTE;
  const GenerativePalette loop(recipe);
  recipe.domain = PaletteDomain::STRAIGHT;
  const GenerativePalette straight(recipe);
  const auto check_join = [&](float t, float edge) {
    const auto color = loop.get(t).color;
    const auto expected = straight.get(edge).color;
    HS_EXPECT_NEAR(color.r, expected.r, 2);
    HS_EXPECT_NEAR(color.g, expected.g, 2);
    HS_EXPECT_NEAR(color.b, expected.b, 2);
  };
  for (float delta : {-1e-6f, 0.0f, 1e-6f}) {
    check_join(2.0f / 3.0f + delta, 1.0f);
    check_join(delta > 0.0f ? delta : 1.0f + delta, 0.0f);
  }
}

/** @brief Generative palette resolves axes and harmony. */
inline void test_generative_palette_resolves_axes_and_harmony() {
  PaletteRecipe recipe = PaletteRecipes::profile(PaletteDomain::STRAIGHT,
                                                 PaletteHarmony::COMPLEMENTARY,
                                                 AxisCurve::ASCENDING, 0.0f);
  recipe.lightness.center = 0.5f;
  recipe.lightness.range = 0.6f;
  const GenerativePalette palette(recipe);
  const auto keys = palette.snapshot();
  const auto key0 = GenerativePalette::snapshot_key(keys, 0);
  const auto key1 = GenerativePalette::snapshot_key(keys, 1);

  HS_EXPECT_EQ(keys.key_count, 2);
  HS_EXPECT_NEAR(key0.L, 0.2f, 3e-4f);
  HS_EXPECT_NEAR(key1.L, 0.8f, 3e-4f);
  HS_EXPECT_NEAR(key1.h - key0.h, math::PI_F, 1e-5f);

  recipe.lightness.curve = AxisCurve::BELL;
  const GenerativePalette bell(recipe);
  HS_EXPECT_NEAR(bell.diagnose(0.0f).L, 0.2f, 1e-5f);
  HS_EXPECT_NEAR(bell.diagnose(0.5f).L, 0.8f, 1e-5f);
  HS_EXPECT_NEAR(bell.diagnose(1.0f).L, 0.2f, 1e-5f);

  recipe.hue.direction = HueDirection::CLOCKWISE;
  const auto clockwise = GenerativePalette(recipe).snapshot();
  HS_EXPECT_NEAR(GenerativePalette::snapshot_key(clockwise, 1).h -
                     GenerativePalette::snapshot_key(clockwise, 0).h,
                 -math::PI_F, 1e-5f);

  recipe.hue.direction = HueDirection::COUNTERCLOCKWISE;
  recipe.hue.harmony = PaletteHarmony::TETRADIC;
  recipe.hue.spread_turns = 1.0f / 6.0f;
  const auto tetradic = GenerativePalette(recipe).snapshot();
  HS_EXPECT_NEAR(GenerativePalette::snapshot_key(tetradic, 1).h -
                     GenerativePalette::snapshot_key(tetradic, 0).h,
                 math::PI_F / 3.0f, 1e-5f);
  HS_EXPECT_NEAR(GenerativePalette::snapshot_key(tetradic, 2).h -
                     GenerativePalette::snapshot_key(tetradic, 0).h,
                 math::PI_F, 1e-5f);

  recipe.hue.harmony = PaletteHarmony::SQUARE;
  const auto square = GenerativePalette(recipe).snapshot();
  for (int i = 1; i < 4; ++i)
    HS_EXPECT_NEAR(GenerativePalette::snapshot_key(square, i).h -
                       GenerativePalette::snapshot_key(square, i - 1).h,
                   0.5f * math::PI_F, 1e-5f);
}

/**
 * @brief Torsion shears hue by lightness, is range-validated, and gates morphs.
 */
inline void test_generative_palette_hue_torsion() {
  constexpr float TORSION = 0.75f;
  PaletteRecipe recipe = PaletteRecipes::profile(
      PaletteDomain::STRAIGHT, PaletteHarmony::ANALOGOUS, AxisCurve::ASCENDING,
      0.1f, 0.5f);
  const GenerativePalette flat(recipe);
  recipe.hue_torsion = TORSION;
  const GenerativePalette sheared(recipe);
  HS_EXPECT_NEAR(flat.palette_hue_torsion(), 0.0f, 1e-6f);
  HS_EXPECT_NEAR(sheared.palette_hue_torsion(), TORSION, 1e-6f);

  const int key_count = flat.palette_key_count();
  HS_EXPECT_EQ(key_count, 3);
  for (int i = 0; i < key_count; ++i) {
    const OKLCH base = flat.resolved_oklch_key(i);
    const OKLCH torsioned = sheared.resolved_oklch_key(i);
    HS_EXPECT_NEAR(torsioned.L, base.L, 1e-6f);
    HS_EXPECT_NEAR(torsioned.h, base.h + TORSION * (base.L - 0.5f), 1e-5f);
  }
  // The end keys sit off mid-lightness, so the shear is not a no-op.
  const float end_shear =
      sheared.resolved_oklch_key(0).h - flat.resolved_oklch_key(0).h;
  HS_EXPECT_GT(fabsf(end_shear), 0.1f);

  for (const float t : {0.0f, 0.25f, 0.5f, 0.75f, 1.0f}) {
    const auto plain = flat.diagnose(t);
    HS_EXPECT_NEAR(plain.h_final, plain.h_path, 1e-6f);
    const auto twisted = sheared.diagnose(t);
    HS_EXPECT_NEAR(twisted.h_final - twisted.h_path,
                   TORSION * (twisted.L - 0.5f), 1e-5f);
  }

  GenerativePalette output;
  PaletteRecipe canonical;
  PaletteCompileStatus status;
  PaletteRecipe over = PaletteRecipes::balanced_analogous(0.0f);
  over.hue_torsion = 100.0f;
  HS_EXPECT_FALSE(
      GenerativePalette::try_compile(over, output, canonical, status));
  HS_EXPECT_EQ(status.code, PaletteCompileCode::HUE_LIMIT);
  HS_EXPECT_EQ(status.field, PaletteRecipeField::HUE_TORSION);

  over.hue_torsion = std::numeric_limits<float>::quiet_NaN();
  HS_EXPECT_FALSE(
      GenerativePalette::try_compile(over, output, canonical, status));
  HS_EXPECT_EQ(status.code, PaletteCompileCode::NON_FINITE);
  HS_EXPECT_EQ(status.field, PaletteRecipeField::HUE_TORSION);

  PaletteRecipe legal = PaletteRecipes::balanced_analogous(0.0f);
  legal.hue_torsion = -TORSION;
  HS_EXPECT_TRUE(
      GenerativePalette::try_compile(legal, output, canonical, status));
  HS_EXPECT_EQ(status.code, PaletteCompileCode::OK);
  HS_EXPECT_NEAR(canonical.hue_torsion, -TORSION, 1e-6f);
  HS_EXPECT_NEAR(output.palette_hue_torsion(), -TORSION, 1e-6f);

  PaletteRecipe untwisted = PaletteRecipes::balanced_analogous(0.0f);
  PaletteRecipe twisted_recipe = untwisted;
  twisted_recipe.hue_torsion = TORSION;
  const GenerativePalette morph_a(untwisted);
  const GenerativePalette morph_b(twisted_recipe);
  HS_EXPECT_FALSE(morph_a.morph_compatible(morph_b));
  HS_EXPECT_FALSE(morph_b.morph_compatible(morph_a));
  untwisted.hue_torsion = TORSION;
  HS_EXPECT_TRUE(GenerativePalette(untwisted).morph_compatible(morph_b));
}

/** @brief Generative palette blue cusp is continuous. */
inline void test_generative_palette_blue_cusp_is_continuous() {
  PaletteRecipe recipe;
  recipe.hue.mode = HueMode::SWEEP;
  recipe.hue.base_turns = 98.0f / 256.0f;
  recipe.hue.sweep_turns = 1.0f;
  recipe.chroma.axis.center = 1.0f;
  recipe.chroma.headroom = 1.0f;
  recipe.lightness.curve = AxisCurve::ASCENDING;
  recipe.lightness.center = 0.495f;
  recipe.lightness.range = 0.41f;
  const GenerativePalette palette(recipe);

  auto previous = palette.diagnose(0.0f);
  float largest_chroma_step = 0.0f;
  for (int i = 1; i < 256; ++i) {
    const auto current = palette.diagnose(i / 255.0f);
    largest_chroma_step =
        hs_test::fold_worst(largest_chroma_step, fabsf(current.C - previous.C));
    HS_EXPECT_FALSE(current.fallback_mapped);
    previous = current;
  }
  HS_EXPECT_LT(largest_chroma_step, 0.04f);
}

/** @brief Generative palette local gamut stays in gamut. */
inline void test_generative_palette_local_gamut_stays_in_gamut() {
  PaletteRecipe recipe =
      PaletteRecipes::profile(PaletteDomain::STRAIGHT, PaletteHarmony::TRIADIC,
                              AxisCurve::BELL, 0.17f, 0.86f);
  recipe.lightness.center = 0.52f;
  recipe.lightness.range = 0.72f;
  const GenerativePalette palette(recipe);
  for (int i = 0; i < 256; ++i) {
    const auto diagnostic = palette.diagnose(i / 255.0f);
    HS_EXPECT_FALSE(diagnostic.fallback_mapped);
    HS_EXPECT_TRUE(diagnostic.C <= diagnostic.C_max + 1e-5f);
  }
}

/** @brief Generated samples satisfy the declared palette domain invariants. */
inline void test_generative_palette_domain_invariants() {
  const GenerativePalette mirror(
      PaletteRecipes::profile(PaletteDomain::MIRROR, PaletteHarmony::ANALOGOUS,
                              AxisCurve::BELL, 0.31f));
  alignas(std::max_align_t)
      uint8_t storage[BakedPalette::required_arena_bytes()];
  Arena arena(storage, sizeof(storage));
  BakedPaletteStorage baked;
  baked.bake(arena, mirror);
  for (int i = 0; i < 128; ++i) {
    const Pixel left = baked.get(i / 255.0f).color;
    const Pixel right = baked.get((255 - i) / 255.0f).color;
    HS_EXPECT_EQ(left, right);
  }

  const GenerativePalette loop(PaletteRecipes::isolight_spectral_loop(0.13f));
  arena.reset();
  baked.bake(arena, loop);
  const Color4 first = baked.get(0.0f);
  const Color4 last = baked.get(1.0f);
  HS_EXPECT_EQ(first.color, last.color);
  HS_EXPECT_EQ(first.alpha, last.alpha);

  auto recipe = PaletteRecipes::profile(PaletteDomain::VIGNETTE,
                                        PaletteHarmony::ANALOGOUS,
                                        AxisCurve::CONSTANT, 0.31f);
  recipe.easing = SegmentEase::COSINE;
  const GenerativePalette vignette(recipe);
  HS_EXPECT_NEAR(vignette.diagnose(0.05f).L, 0.5f * vignette.diagnose(0.1f).L,
                 1e-5f);
  HS_EXPECT_NEAR(vignette.diagnose(0.95f).L, 0.5f * vignette.diagnose(0.9f).L,
                 1e-5f);

  recipe.domain = PaletteDomain::FALLOFF;
  constexpr float FADE_BEGIN = 2.0f / 3.0f;
  for (int percent : {80, 90}) {
    HS_CONTEXT("falloff_start_percent", percent);
    const float end = percent / 100.0f;
    recipe.falloff_start = end;
    const GenerativePalette falloff(recipe);
    float previous = falloff.diagnose(FADE_BEGIN).L;
    HS_EXPECT_GT(previous, 0.0f);
    HS_EXPECT_NEAR(falloff.diagnose((FADE_BEGIN + end) * 0.5f).L,
                   0.5f * previous, 1e-5f);
    for (int i = 1; i <= 32; ++i) {
      const float t = FADE_BEGIN + (end - FADE_BEGIN) * (i / 32.0f);
      const float current = falloff.diagnose(t).L;
      HS_EXPECT_LE(current, previous);
      previous = current;
    }
    HS_EXPECT_NEAR(falloff.diagnose(end - 1e-5f).L, 0.0f, 1e-5f);
  }
}

/** @brief Morph policies expose the expected interpolation capabilities. */
inline void test_generative_palette_morph_policy_contracts() {
  const GenerativePalette from(PaletteRecipes::balanced_analogous(0.1f));
  const GenerativePalette to(PaletteRecipes::balanced_analogous(0.3f));
  PaletteRecipe policy_recipe = PaletteRecipes::isolight_spectral_loop(0.5f);
  policy_recipe.color_path = ColorPath::OKLAB_CARTESIAN;
  policy_recipe.chroma.headroom = 0.8f;
  const GenerativePalette policy(policy_recipe);
  HS_EXPECT_TRUE(from.morph_compatible(to));
  HS_EXPECT_TRUE(policy.palette_domain() != from.palette_domain());
  HS_EXPECT_TRUE(policy.palette_color_path() != from.palette_color_path());
  HS_EXPECT_TRUE(policy.palette_headroom() != from.palette_headroom());
  GenerativePalette whole = policy;
  whole.morph_palettes(from, to, 0.5f);
  HS_EXPECT_EQ(whole.palette_domain(), from.palette_domain());
  HS_EXPECT_EQ(whole.palette_color_path(), from.palette_color_path());
  HS_EXPECT_EQ(whole.palette_headroom(), from.palette_headroom());
  GenerativePalette keys = policy;
  keys.morph_snapshots(from.snapshot(), to.snapshot(), 0.5f);
  HS_EXPECT_EQ(keys.palette_domain(), policy.palette_domain());
  HS_EXPECT_EQ(keys.palette_color_path(), policy.palette_color_path());
  HS_EXPECT_EQ(keys.palette_headroom(), policy.palette_headroom());
}

/** @brief Snapshot interpolation crosses the hue seam by the short arc. */
inline void test_generative_palette_snapshot_morph() {
  GenerativePalette from(PaletteRecipes::balanced_analogous(0.0f));
  auto recipe = PaletteRecipes::balanced_analogous(0.75f);
  recipe.lightness.center = 0.4f;
  recipe.chroma.axis.center = 0.8f;
  const GenerativePalette to(recipe);
  const auto first = from.snapshot();
  const auto last = to.snapshot();

  from.morph_snapshots(first, last, 0.5f);
  const auto middle = from.snapshot();
  HS_EXPECT_EQ(middle.key_count, 3);
  for (int i = 0; i < middle.key_count; ++i) {
    HS_CONTEXT("key", i);
    const auto a = GenerativePalette::snapshot_key(first, i);
    const auto b = GenerativePalette::snapshot_key(last, i);
    const auto key = GenerativePalette::snapshot_key(middle, i);
    HS_EXPECT_NEAR(key.L, 0.5f * (a.L + b.L), 3e-4f);
    HS_EXPECT_NEAR(key.chroma, 0.5f * (a.chroma + b.chroma), 3e-4f);
    const float hue = a.h + 0.5f * wrap_hue_delta(b.h - a.h);
    HS_EXPECT_NEAR(wrap_hue_delta(key.h - hue), 0.0f, 1e-4f);
  }

  from.morph_snapshots(first, last, 1.0f);
  const GenerativePalette::Snapshot target = from.snapshot();
  HS_EXPECT_EQ(std::memcmp(&target, &last, sizeof(last)), 0);
}

/**
 * @brief Pins the key-morph hue path against a chain that accumulates past half
 *        a turn.
 * @details Each adjacent hue delta stays under half a turn, but the third key's
 * summed travel exceeds it; folding that into (-pi, pi] would sweep it backwards.
 */
inline void test_generative_palette_morph_accumulates_segment_deltas() {
  PaletteRecipe recipe;
  recipe.hue.mode = HueMode::CUSTOM;
  const GenerativePalette from(recipe);
  recipe.hue.custom_turns[1] = 0.4f;
  recipe.hue.custom_turns[2] = 0.8f;
  const GenerativePalette to(recipe);
  HS_EXPECT_TRUE(from.morph_compatible(to));
  HS_EXPECT_EQ(from.palette_key_count(), (uint8_t)3);

  GenerativePalette morph;
  morph.morph_palettes(from, to, 0.5f);
  for (int i = 0; i < 3; ++i) {
    const float start = from.resolved_oklch_key(i).h;
    const float travel = to.resolved_oklch_key(i).h - start;
    HS_EXPECT_NEAR(morph.resolved_oklch_key(i).h, start + 0.5f * travel, 1e-3f);
  }

  PaletteRecipe sweep;
  sweep.domain = PaletteDomain::STRAIGHT;
  sweep.hue.mode = HueMode::SWEEP;
  sweep.hue.sweep_turns = 0.0f;
  sweep.chroma.axis.center = 0.6f;
  sweep.chroma.axis.curve = AxisCurve::CONSTANT;
  const GenerativePalette still(sweep);
  sweep.hue.sweep_turns = 1.0f;
  const GenerativePalette turn(sweep);
  for (bool forward : {false, true}) {
    const auto &source = forward ? still : turn;
    const auto &target = forward ? turn : still;
    morph.morph_palettes(source, target, 0.999f);
    for (float t : {0.25f, 0.5f, 0.75f})
      HS_EXPECT_NEAR(morph.diagnose(t).h_path, target.diagnose(t).h_path,
                     0.007f);
  }
}

/**
 * @brief Pins the snapshot encode against dropping a key's hue.
 * @details The snapshot chroma quantum is coarser than the is_chromatic()
 * threshold, so the encode lifts chromatic keys to one quantum rather than
 * rounding them to gray.
 */
inline void test_generative_palette_snapshot_keeps_faint_chroma_chromatic() {
  PaletteRecipe recipe;
  recipe.chroma.axis.curve = AxisCurve::CUSTOM;
  for (int i = 0; i < PALETTE_MAX_KEYS; ++i)
    recipe.chroma.axis.custom[i] = 0.5f;
  recipe.chroma.axis.custom[1] = 1e-5f;
  const GenerativePalette palette(recipe);
  const GenerativePalette::Snapshot snapshot = palette.snapshot();
  const float chroma = GenerativePalette::snapshot_key(snapshot, 1).chroma;
  HS_EXPECT_GT(chroma, 0.0f);
  HS_EXPECT_GE(chroma, OKLCH_ACHROMATIC_C);
  HS_EXPECT_LT(chroma, 1e-3f);
}

/** @brief A one-sided gray key morphs continuously at both palette endpoints. */
inline void test_generative_palette_morph_gray_key_is_continuous() {
  const GenerativePalette from(PaletteRecipes::from_colors(
      PaletteDomain::STRAIGHT, CPixel(255, 255, 255), CPixel(255, 0, 0),
      CPixel(0, 0, 255)));
  const GenerativePalette to(
      PaletteRecipes::from_colors(PaletteDomain::STRAIGHT, CPixel(0, 255, 0),
                                  CPixel(255, 0, 0), CPixel(0, 0, 255)));
  HS_EXPECT_TRUE(from.morph_compatible(to));
  HS_EXPECT_LT(GenerativePalette::snapshot_key(from.snapshot(), 0).chroma,
               OKLCH_ACHROMATIC_C);
  for (const bool reverse : {false, true}) {
    const auto &start = reverse ? to : from;
    const auto &finish = reverse ? from : to;
    for (const float progress : {0.001f, 0.999f}) {
      GenerativePalette morph;
      morph.morph_palettes(start, finish, progress);
      const auto &endpoint = progress < 0.5f ? start : finish;
      for (const float coordinate : {0.125f, 0.25f, 0.375f, 0.625f, 0.75f}) {
        const auto expected = endpoint.diagnose(coordinate);
        const auto actual = morph.diagnose(coordinate);
        HS_EXPECT_GT(expected.C, 0.01f);
        HS_EXPECT_NEAR(wrap_hue_delta(actual.h_path - expected.h_path), 0.0f,
                       0.02f);
      }
    }
  }
}

/** @brief A key gray at both morph endpoints keeps its neighbor's hue. */
inline void test_generative_palette_morph_gray_key_keeps_neighbor_hue() {
  const GenerativePalette from(PaletteRecipes::from_colors(
      PaletteDomain::STRAIGHT, CPixel(255, 255, 255), CPixel(0, 0, 255),
      CPixel(255, 0, 0)));
  const GenerativePalette to(
      PaletteRecipes::from_colors(PaletteDomain::STRAIGHT, CPixel(0, 0, 0),
                                  CPixel(0, 0, 255), CPixel(255, 0, 0)));
  HS_EXPECT_TRUE(from.morph_compatible(to));
  const float blue_hue = from.resolved_oklch_key(1).h;
  for (const float progress : {0.25f, 0.5f, 0.75f}) {
    GenerativePalette morph;
    morph.morph_palettes(from, to, progress);
    HS_EXPECT_NEAR(morph.resolved_oklch_key(0).h, blue_hue, 1e-4f);
    for (int i = 0; i <= 8; ++i) {
      const Pixel color = morph.get(i / 16.0f).color;
      HS_EXPECT_GE(color.b, color.g);
    }
  }
}

/** @brief Generative palette morph target aliases this. */
inline void test_generative_palette_morph_target_aliases_this() {
  const GenerativePalette from(PaletteRecipes::balanced_analogous(0.0f));
  const GenerativePalette to(PaletteRecipes::balanced_analogous(0.25f));
  GenerativePalette expected;
  expected.morph_palettes(from, to, 0.25f);
  GenerativePalette aliased = to;
  aliased.morph_palettes(from, aliased, 0.25f);
  for (int i = 0; i <= 16; ++i) {
    const Pixel landed = aliased.get(i / 16.0f).color;
    const Pixel reference = expected.get(i / 16.0f).color;
    HS_EXPECT_EQ(landed, reference);
  }
}

/** @brief Generative palette snapshot morph closes loop. */
inline void test_generative_palette_snapshot_morph_closes_loop() {
  GenerativePalette morph(PaletteRecipes::isolight_spectral_loop(0.13f));
  const GenerativePalette target(PaletteRecipes::isolight_spectral_loop(0.37f));
  morph.morph_snapshots(morph.snapshot(), target.snapshot(), 1.0f);
  for (int i = 0; i <= 16; ++i) {
    const Pixel landed = morph.get(i / 16.0f).color;
    const Pixel expected = target.get(i / 16.0f).color;
    HS_EXPECT_EQ(landed, expected);
  }
}

/** @brief Generative palette cartesian path neutralizes midpoint. */
inline void test_generative_palette_cartesian_path_neutralizes_midpoint() {
  PaletteRecipe arc_recipe = PaletteRecipes::profile(
      PaletteDomain::STRAIGHT, PaletteHarmony::COMPLEMENTARY,
      AxisCurve::CONSTANT, 0.0f, 0.72f);
  PaletteRecipe cartesian_recipe = arc_recipe;
  cartesian_recipe.color_path = ColorPath::OKLAB_CARTESIAN;
  const GenerativePalette arc(arc_recipe);
  const GenerativePalette cartesian(cartesian_recipe);
  HS_EXPECT_TRUE(cartesian.diagnose(0.25f).C < arc.diagnose(0.25f).C);
  HS_EXPECT_TRUE(cartesian.diagnose(0.25f).C <
                 cartesian.diagnose(0.0f).C * 0.8f);
  HS_EXPECT_TRUE(cartesian.diagnose(0.5f).C <
                 cartesian.diagnose(0.0f).C * 0.4f);
  HS_EXPECT_TRUE(cartesian.diagnose(0.75f).C <
                 cartesian.diagnose(1.0f).C * 0.8f);
}

/** @brief Generative palette rejects unavailable path minimum. */
inline void test_generative_palette_rejects_unavailable_path_minimum() {
  PaletteRecipe input;
  input.chroma.basis = ChromaBasis::PATH_MINIMUM;
  GenerativePalette output;
  PaletteRecipe canonical;
  PaletteCompileStatus status;
  HS_EXPECT_FALSE(
      GenerativePalette::try_compile(input, output, canonical, status));
  HS_EXPECT_EQ(status.code, PaletteCompileCode::INVALID_ENUM);
  HS_EXPECT_EQ(status.field, PaletteRecipeField::CHROMA_BASIS);
}

/** @brief Generative palette absolute basis canonicalizes headroom. */
inline void test_generative_palette_absolute_basis_canonicalizes_headroom() {
  PaletteRecipe input = PaletteRecipes::from_oklch_keys(
      PaletteDomain::STRAIGHT, OKLCH{0.5f, 0.10f, 0.0f},
      OKLCH{0.6f, 0.12f, 1.0f}, OKLCH{0.7f, 0.08f, 2.0f});
  HS_EXPECT_EQ(input.chroma.basis, ChromaBasis::ABSOLUTE);
  input.chroma.headroom = 0.8f;

  GenerativePalette output;
  PaletteRecipe canonical;
  PaletteCompileStatus status;
  HS_EXPECT_TRUE(
      GenerativePalette::try_compile(input, output, canonical, status));
  HS_EXPECT_EQ(status.code, PaletteCompileCode::OK);
  HS_EXPECT_EQ(canonical.chroma.headroom, 1.0f);
  const uint64_t headroom_bit =
      uint64_t{1} << static_cast<uint8_t>(PaletteRecipeField::CHROMA_HEADROOM);
  HS_EXPECT_TRUE((status.adjustments.canonicalized_fields & headroom_bit) != 0);
}

/** @brief Generative palette get clamps out of range. */
inline void test_generative_palette_get_clamps_out_of_range() {
  const GenerativePalette palette(PaletteRecipes::balanced_analogous(0.2f));
  const Pixel low = palette.get(-1.0f).color;
  const Pixel first = palette.get(0.0f).color;
  const Pixel high = palette.get(2.0f).color;
  const Pixel last = palette.get(1.0f).color;
  HS_EXPECT_EQ(low, first);
  HS_EXPECT_EQ(high, last);
}

/** @brief NaN samples return the palette's upper endpoint. */
inline void test_generative_palette_get_nan_saturates_to_endpoint() {
  constexpr float NAN_VALUE = std::numeric_limits<float>::quiet_NaN();
  PaletteRecipe recipe =
      PaletteRecipes::profile(PaletteDomain::STRAIGHT, PaletteHarmony::TRIADIC,
                              AxisCurve::CONSTANT, 0.0f, 0.86f);
  const GenerativePalette straight(recipe);
  HS_EXPECT_EQ(straight.get(NAN_VALUE).color, straight.get(1.0f).color);

  recipe.domain = PaletteDomain::LOOP;
  recipe.color_path = ColorPath::OKLAB_CARTESIAN;
  recipe.input = {.offset = 0.25f, .span = 0.5f};
  const GenerativePalette loop(recipe);
  HS_EXPECT_EQ(loop.get(NAN_VALUE).color, loop.get(1.0f).color);
}

/** @brief Compatible palette recipes admit their declared morph path. */
inline void test_generative_palette_morph_compatible() {
  const GenerativePalette a(PaletteRecipes::balanced_analogous(0.0f));
  const GenerativePalette b(PaletteRecipes::balanced_analogous(0.75f));
  HS_EXPECT_TRUE(a.morph_compatible(b));
  HS_EXPECT_TRUE(b.morph_compatible(a));

  const GenerativePalette mirrored(PaletteRecipes::harmony(
      PaletteDomain::MIRROR, PaletteHarmony::ANALOGOUS, 0.0f));
  HS_EXPECT_FALSE(a.morph_compatible(mirrored));

  const GenerativePalette two_keys(PaletteRecipes::harmony(
      PaletteDomain::STRAIGHT, PaletteHarmony::COMPLEMENTARY, 0.0f));
  HS_EXPECT_FALSE(a.morph_compatible(two_keys));

  PaletteRecipe tight = PaletteRecipes::balanced_analogous(0.0f);
  tight.chroma.headroom = 0.8f;
  HS_EXPECT_FALSE(a.morph_compatible(GenerativePalette(tight)));

  PaletteRecipe mixed_lightness = PaletteRecipes::balanced_analogous(0.75f);
  mixed_lightness.lightness.curve = AxisCurve::ASCENDING;
  mixed_lightness.lightness.range = 0.4f;
  HS_EXPECT_FALSE(a.morph_compatible(GenerativePalette(mixed_lightness)));

  PaletteRecipe mixed_chroma = PaletteRecipes::balanced_analogous(0.75f);
  mixed_chroma.chroma.axis.curve = AxisCurve::DESCENDING;
  mixed_chroma.chroma.axis.range = 0.4f;
  HS_EXPECT_FALSE(a.morph_compatible(GenerativePalette(mixed_chroma)));

  const GenerativePalette loop_one(
      PaletteRecipes::isolight_spectral_loop(0.0f));
  const GenerativePalette loop_shifted(
      PaletteRecipes::isolight_spectral_loop(0.4f));
  HS_EXPECT_TRUE(loop_one.morph_compatible(loop_shifted));
  PaletteRecipe two_turn = PaletteRecipes::isolight_spectral_loop(0.0f);
  two_turn.hue.sweep_turns = 2.0f;
  HS_EXPECT_FALSE(loop_one.morph_compatible(GenerativePalette(two_turn)));
}

/** @brief Palettes that differ in one evaluation-policy field are not
 *  morph-compatible in either direction. */
inline void test_generative_palette_morph_requires_equal_policy() {
  const auto expect_incompatible = [](const PaletteRecipe &from,
                                      const PaletteRecipe &to) {
    const GenerativePalette a(from), b(to);
    HS_EXPECT_FALSE(a.morph_compatible(b));
    HS_EXPECT_FALSE(b.morph_compatible(a));
  };

  PaletteRecipe baseline = PaletteRecipes::balanced_analogous(0.0f);
  baseline.domain = PaletteDomain::FALLOFF;
  baseline.easing = SegmentEase::COSINE;
  baseline.color_path = ColorPath::OKLCH_ARC;
  baseline.falloff_start = 0.9f;
  baseline.input = {.offset = 0.0f, .span = 0.5f};
  // ABSOLUTE canonicalizes headroom to 1.
  baseline.chroma.basis = ChromaBasis::LOCAL_GAMUT;
  baseline.chroma.headroom = 1.0f;
  HS_EXPECT_TRUE(GenerativePalette(baseline).morph_compatible(
      GenerativePalette(baseline)));

  struct PolicyChange {
    const char *field;
    void (*apply)(PaletteRecipe &);
  };
  const PolicyChange CHANGES[] = {
      {"easing", [](PaletteRecipe &r) { r.easing = SegmentEase::LINEAR; }},
      {"color_path",
       [](PaletteRecipe &r) { r.color_path = ColorPath::OKLAB_CARTESIAN; }},
      {"chroma_basis",
       [](PaletteRecipe &r) { r.chroma.basis = ChromaBasis::ABSOLUTE; }},
      {"falloff_start", [](PaletteRecipe &r) { r.falloff_start = 0.8f; }},
      {"input_offset", [](PaletteRecipe &r) { r.input.offset = 0.25f; }},
      {"input_span", [](PaletteRecipe &r) { r.input.span = 0.75f; }},
  };
  for (const PolicyChange &change : CHANGES) {
    HS_CONTEXT(change.field);
    PaletteRecipe changed = baseline;
    change.apply(changed);
    expect_incompatible(baseline, changed);
  }

  HS_CONTEXT("complementary_harmony");
  const PaletteRecipe complementary = PaletteRecipes::harmony(
      PaletteDomain::STRAIGHT, PaletteHarmony::COMPLEMENTARY, 0.0f);
  PaletteRecipe half_turn = complementary;
  half_turn.hue.mode = HueMode::SWEEP;
  half_turn.hue.sweep_turns = 0.5f;
  expect_incompatible(complementary, half_turn);
}

/** @brief Shifting custom keys a whole turn apart preserves the loop seam. */
inline void test_generative_palette_custom_loop_closure() {
  PaletteRecipe recipe;
  recipe.domain = PaletteDomain::LOOP;
  recipe.hue.mode = HueMode::CUSTOM;
  for (const auto direction :
       {HueDirection::CLOCKWISE, HueDirection::COUNTERCLOCKWISE}) {
    recipe.hue.direction = direction;
    for (const float turn : {-1.0f, 1.0f}) {
      recipe.hue.custom_turns = {0.0f, turn * 0.5f, turn};
      const GenerativePalette original(recipe);
      for (const float base : {-0.3f, 0.25f, 0.3f, 0.7f, 12.8f}) {
        recipe.hue.custom_turns = {base, base + turn * 0.5f, base + turn};
        const GenerativePalette shifted(recipe);
        HS_EXPECT_TRUE(original.morph_compatible(shifted));
        HS_EXPECT_NEAR(shifted.diagnose(1.0f).h_path,
                       shifted.resolved_oklch_key(2).h, 1e-5f);
      }
    }
  }
}

/** @brief A harmony loop keeps its closing direction when its base hue moves. */
inline void test_generative_palette_harmony_loop_closure() {
  for (const auto harmony :
       {PaletteHarmony::COMPLEMENTARY, PaletteHarmony::ANALOGOUS}) {
    auto recipe = PaletteRecipes::harmony(PaletteDomain::LOOP, harmony, 0.0f);
    recipe.hue.spread_turns = 0.25f;
    const GenerativePalette original(recipe);
    recipe.hue.base_turns = 0.7f;
    const GenerativePalette shifted(recipe);
    HS_EXPECT_TRUE(original.morph_compatible(shifted));
    HS_EXPECT_TRUE(shifted.morph_compatible(original));
  }
}

/** Worst channel gap measured at a 0.001 morph step from either endpoint. */
constexpr int MEASURED_MORPH_ENDPOINT_DELTA = 80;
/** Headroom over the measured gap. */
constexpr int MORPH_ENDPOINT_HEADROOM = 2;
/** Endpoint-approach allowance for a 0.001 morph step, 16-bit scale. */
constexpr int MORPH_ENDPOINT_TOLERANCE =
    MEASURED_MORPH_ENDPOINT_DELTA * MORPH_ENDPOINT_HEADROOM;
/** Endpoint step for the mixed-curve arms, whose axes are further apart. */
constexpr float MIXED_CURVE_ENDPOINT_STEP = 0.0001f;

/** @brief Generative palette morph mixed curves continuous. */
inline void test_generative_palette_morph_mixed_curves_continuous() {
  const GenerativePalette from(PaletteRecipes::balanced_analogous(0.1f));
  PaletteRecipe custom_recipe = PaletteRecipes::balanced_analogous(0.1f);
  custom_recipe.lightness.curve = AxisCurve::CUSTOM;
  custom_recipe.lightness.custom[0] = 0.9f;
  custom_recipe.lightness.custom[1] = 0.2f;
  custom_recipe.lightness.custom[2] = 0.9f;
  const GenerativePalette to(custom_recipe);

  alignas(std::max_align_t) static uint8_t
      buf[4 * BakedPalette::required_arena_bytes()];
  Arena arena(buf, sizeof(buf));
  BakedPaletteStorage from_lut;
  from_lut.bake(arena, from);
  BakedPaletteStorage to_lut;
  to_lut.bake(arena, to);
  BakedPaletteStorage morph_lut;
  morph_lut.bake(arena, from);

  GenerativePalette morph;
  morph.morph_palettes(from, to, 0.999f);
  morph_lut.rebake(morph);
  std::printf("  [morph-endpoint] to worst=%d\n",
              expect_baked_near(morph_lut, to_lut, MORPH_ENDPOINT_TOLERANCE));

  morph.morph_palettes(from, to, 0.001f);
  morph_lut.rebake(morph);
  std::printf("  [morph-endpoint] from worst=%d\n",
              expect_baked_near(morph_lut, from_lut, MORPH_ENDPOINT_TOLERANCE));

  // A snapshot morph between two analytic curves must not snap back to either
  // curve at the endpoints: the interior collapses the mixed pair to CUSTOM.
  const PaletteRecipe bell_recipe =
      PaletteRecipes::profile(PaletteDomain::STRAIGHT,
                              PaletteHarmony::ANALOGOUS, AxisCurve::BELL, 0.1f);
  const GenerativePalette bell(bell_recipe);
  const GenerativePalette::Snapshot bell_keys = bell.snapshot();
  const GenerativePalette::Snapshot ascending_keys =
      GenerativePalette(PaletteRecipes::profile(PaletteDomain::STRAIGHT,
                                                PaletteHarmony::ANALOGOUS,
                                                AxisCurve::ASCENDING, 0.1f))
          .snapshot();
  BakedPaletteStorage endpoint_lut;
  endpoint_lut.bake(arena, bell);

  GenerativePalette snapshot_morph(bell_recipe);
  snapshot_morph.morph_snapshots(bell_keys, ascending_keys, 0.0f);
  endpoint_lut.rebake(snapshot_morph);
  snapshot_morph.morph_snapshots(bell_keys, ascending_keys,
                                 MIXED_CURVE_ENDPOINT_STEP);
  morph_lut.rebake(snapshot_morph);
  std::printf(
      "  [morph-endpoint] mixed-curve from worst=%d\n",
      expect_baked_near(morph_lut, endpoint_lut, MORPH_ENDPOINT_TOLERANCE));

  snapshot_morph.morph_snapshots(bell_keys, ascending_keys, 1.0f);
  endpoint_lut.rebake(snapshot_morph);
  snapshot_morph.morph_snapshots(bell_keys, ascending_keys,
                                 1.0f - MIXED_CURVE_ENDPOINT_STEP);
  morph_lut.rebake(snapshot_morph);
  std::printf(
      "  [morph-endpoint] mixed-curve to worst=%d\n",
      expect_baked_near(morph_lut, endpoint_lut, MORPH_ENDPOINT_TOLERANCE));
}

/** @brief Generative palette morph interpolates loop seam. */
inline void test_generative_palette_morph_interpolates_loop_seam() {
  const GenerativePalette a(PaletteRecipes::isolight_spectral_loop(0.0f));
  const GenerativePalette b(PaletteRecipes::isolight_spectral_loop(0.4f));
  GenerativePalette morph;
  for (const float amount : {0.25f, 0.5f, 0.75f}) {
    morph.morph_palettes(a, b, amount);
    const Pixel seam = morph.get(1.0f).color;
    const Pixel start = morph.get(0.0f).color;
    HS_EXPECT_EQ(seam, start);
  }
}

/** @brief Gray keys inherit their chromatic neighbor hue. */
inline void test_generative_palette_gray_keys_use_neighbor_hue() {
  const PaletteRecipe gray_blue =
      PaletteRecipes::from_colors(PaletteDomain::STRAIGHT, CPixel(0, 0, 0),
                                  CPixel(0, 0, 255), CPixel(255, 255, 255));
  HS_EXPECT_NEAR(gray_blue.hue.custom_turns[0], gray_blue.hue.custom_turns[1],
                 1e-6f);
  HS_EXPECT_NEAR(gray_blue.hue.custom_turns[2], gray_blue.hue.custom_turns[1],
                 1e-6f);
}

/** @brief Snapshot lookup clamps an oversized key count. */
inline void test_generative_palette_snapshot_key_clamps_count() {
  PaletteRecipe recipe = PaletteRecipes::balanced_analogous(0.2f);
  recipe.hue.harmony = PaletteHarmony::SQUARE;
  const auto square = GenerativePalette(recipe).snapshot();
  auto oversized = square;
  oversized.key_count = 255;
  const auto bounded_last = GenerativePalette::snapshot_key(square, 3);
  const auto oversized_last = GenerativePalette::snapshot_key(oversized, 254);
  HS_EXPECT_EQ(oversized_last.L, bounded_last.L);
  HS_EXPECT_EQ(oversized_last.chroma, bounded_last.chroma);
  HS_EXPECT_EQ(oversized_last.h, bounded_last.h);
}

} // namespace hs_test::color_tests
