/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Roster-wide slider, snapshot, choreography, interpolation and
 * document contracts.
 */

#include "tests/composed_effect/context.h"
#include "tests/composed_effect/document_values.h"

namespace hs_test::composed_effect_tests {

/** @brief Sweeps the registered slider set over every specialization. */
inline void test_composed_slider_registration() {
#define HS_COMPOSED_SLIDERS(name) check_slider_registration<name>(#name);
  HS_SHADER_PRODUCT_GROUP(HS_COMPOSED_SLIDERS)
#undef HS_COMPOSED_SLIDERS
}

/** @brief Blends wave directions independently of their lengths. */
inline void test_composed_modulation_blends_axes() {
  using Pullback::Modulation::Config;
  using Pullback::Modulation::interpolate;
  const auto check = [](Pattern::SourceKind source, auto member) {
    Config start, end;
    start.source = end.source = source;
    start.evaluation = end.evaluation = Pattern::Evaluation::DIRECT;
    (start.*member).axis = {4.0f, 0.0f, 0.0f};
    (end.*member).axis = {0.0f, 2.0f, 0.0f};
    if constexpr (requires { (start.*member).axis_b; }) {
      (start.*member).axis_b = {0.0f, 0.0f, 4.0f};
      (end.*member).axis_b = {2.0f, 0.0f, 0.0f};
    }
    const auto mid = interpolate(start, end, 0.5f);
    HS_EXPECT_TRUE(Pullback::Modulation::valid(mid));
    HS_EXPECT_VEC((mid.*member).axis, math::Vector(0.5f, 0.5f, 0.0f), 1e-6f);
    if constexpr (requires { (mid.*member).axis_b; }) {
      HS_EXPECT_VEC((mid.*member).axis_b, math::Vector(0.5f, 0.0f, 0.5f),
                    1e-6f);
      (end.*member).axis_b = {0.0f, 0.0f, -2.0f};
      const auto antipodal = interpolate(start, end, 0.5f);
      HS_EXPECT_TRUE(Pullback::Modulation::valid(antipodal));
      HS_EXPECT_EQ((antipodal.*member).axis_b, (end.*member).axis_b);
    }
    HS_EXPECT_EQ((interpolate(start, end, 0.0f).*member).axis,
                 (start.*member).axis);
    HS_EXPECT_EQ((interpolate(start, end, 1.0f).*member).axis,
                 (end.*member).axis);
    HS_EXPECT_EQ((interpolate(start, start, 0.5f).*member).axis,
                 (start.*member).axis);
  };
  check(Pattern::SourceKind::DIRECTIONAL_SINE, &Config::sine);
  check(Pattern::SourceKind::SPHERE_INTERFERENCE, &Config::interference);
  check(Pattern::SourceKind::SPHERE_SMOOTH_GRID, &Config::grid);
}

/** @brief Sweeps the parameter snapshot contract over every specialization. */
inline void test_composed_snapshot_contract() {
#define HS_COMPOSED_SNAPSHOT(name) check_snapshot_contract<name>(#name);
  HS_SHADER_PRODUCT_GROUP(HS_COMPOSED_SNAPSHOT)
#undef HS_COMPOSED_SNAPSHOT
}

/** @brief Sweeps the preset choreography over every specialization. */
inline void test_composed_preset_choreography() {
#define HS_COMPOSED_PRESETS(name) check_preset_choreography<name>(#name);
  HS_SHADER_PRODUCT_GROUP(HS_COMPOSED_PRESETS)
#undef HS_COMPOSED_PRESETS
}

/** @brief Positive logarithmic parameters interpolate within their declared domain. */
inline void test_composed_log_positive_curve() {
  using Pullback::FieldCurve;
  using Control::apply_curve;
  HS_EXPECT_EQ(apply_curve(FieldCurve::LOG_POSITIVE, 1.0f, 81.0f, 0.0f), 1.0f);
  HS_EXPECT_EQ(apply_curve(FieldCurve::LOG_POSITIVE, 1.0f, 81.0f, 1.0f), 81.0f);
  HS_EXPECT_NEAR(apply_curve(FieldCurve::LOG_POSITIVE, 1.0f, 81.0f, 0.25f),
                 3.0f, 1e-5f);
  HS_EXPECT_NEAR(apply_curve(FieldCurve::LOG_POSITIVE, 1.0f, 81.0f, 0.5f), 9.0f,
                 1e-5f);
  HS_EXPECT_NEAR(apply_curve(FieldCurve::LOG_POSITIVE, 81.0f, 1.0f, 0.75f),
                 3.0f, 1e-5f);
}

/** @brief Sweeps the crossfade interpolation over every specialization. */
inline void test_composed_preset_interpolation() {
#define HS_COMPOSED_INTERP(name) check_preset_interpolation<name>(#name);
  HS_SHADER_PRODUCT_GROUP(HS_COMPOSED_INTERP)
#undef HS_COMPOSED_INTERP
}

/** @brief Sweeps the shader-document value pin over every specialization. */
inline void test_composed_document_values() {
#define HS_COMPOSED_DOCUMENTS(name) check_document_values<name>(#name);
  HS_SHADER_PRODUCT_GROUP(HS_COMPOSED_DOCUMENTS)
#undef HS_COMPOSED_DOCUMENTS
}

/**
 * @brief Pins color registration and the generator field table.
 */
inline void test_composed_hand_registered_families() {
  for (const auto &field : Pullback::ColorParams::FIELDS) {
    HS_CONTEXT(field.id);
    HS_EXPECT_TRUE(field.name == nullptr);
  }
  static_assert(Pullback::HasFields<Pullback::MobiusGeneratorParams>);
  for (const ColorSliderBinding &binding : COLOR_SLIDER_BINDINGS) {
    HS_CONTEXT(binding.slider);
    HS_EXPECT_TRUE(find_field<Pullback::ColorParams>(binding.field_id) !=
                   nullptr);
  }
  HS_EXPECT_EQ(std::size(COLOR_SLIDER_BINDINGS),
               Pullback::ColorParams::FIELDS.size());
}

} // namespace hs_test::composed_effect_tests
