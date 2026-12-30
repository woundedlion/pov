/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file ashcloud_shared_color.h
 * @brief AshCloud shared-column dispatch and color qualification. */

#include "effects/AshCloud.h"
#include "tests/composed_effect/float_bits.h"
#include "tests/composed_frame_fixture.h"
#include "tests/pixel_test_util.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "tests/vec_test_util.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <tuple>

namespace hs_test::composed_effect_tests {

namespace ashcloud_shared_tests {
/** @brief Effect owning the fixture resources. */
using FX = AshCloud<288, 144>;
/** @brief Typed stage sequence evaluated by the probe. */
using Pipeline = FX::RenderPipeline;

/** @brief Node positions in the AshCloud pipeline. */
enum StageIndex : size_t {
  ROTATE,     ///< Camera rotation.
  RIPPLE,     ///< Ripple displacement.
  SURFACE,    ///< Curl, lens and projection.
  SOURCE,     ///< Field sample.
  CUTOUT,     ///< Coverage mask.
  PALETTE,    ///< Shared base color.
  NOISE_HUE,  ///< Noise modulation.
  PATH_HUE,   ///< Path modulation.
  STAGE_COUNT ///< Pipeline extent.
};
static_assert(Pipeline::NODE_COUNT == STAGE_COUNT);

/** @brief Evaluates the shared cached color through the pipeline's own stages.
 * @param view Unit view direction.
 * @param frame Frame context supplying the prepared resources.
 * @return Canonical color after the shared cached stages.
 */
inline Color4 staged_shared(const math::Vector &view, const FX::Frame &frame) {
  const auto rotated = Pipeline::NodeAt<ROTATE>::run(
      Pullback::SphereSample{view, 0.0f}, frame.ctx,
      std::get<ROTATE>(frame.prepared));
  const auto rippled = Pipeline::NodeAt<RIPPLE>::run(
      rotated, frame.ctx, std::get<RIPPLE>(frame.prepared));
  const auto projected = Pipeline::NodeAt<SURFACE>::run(
      rippled, frame.ctx, std::get<SURFACE>(frame.prepared));
  const auto sampled = Pipeline::NodeAt<SOURCE>::run(
      projected, frame.ctx, std::get<SOURCE>(frame.prepared));
  const auto covered = Pipeline::NodeAt<CUTOUT>::run(
      sampled, frame.ctx, std::get<CUTOUT>(frame.prepared));
  Pullback::ColorSample color;
  const bool ready = Pipeline::NodeAt<PALETTE>::run_shared_base(
      covered, frame.ctx, std::get<PALETTE>(frame.prepared), color);
  HS_EXPECT_TRUE(ready);
  Pipeline::NodeAt<NOISE_HUE>::run_phase(color, frame.ctx,
                                         std::get<NOISE_HUE>(frame.prepared));
  Pipeline::NodeAt<PATH_HUE>::run_phase(color, frame.ctx,
                                        std::get<PATH_HUE>(frame.prepared));
  return Pullback::finish_color_sample(color);
}

} // namespace ashcloud_shared_tests

/** @brief Staged shared color and the column shader both match the canonical shade exactly. */
inline void test_ash_cloud_shared_color_identity() {
  using namespace ashcloud_shared_tests;
  reset_globals();
  pin_frame_clock(0);
  FX effect;
  effect.init();
  for (int frame_index = 1; frame_index <= 16; ++frame_index) {
    draw_pinned_frame(effect, frame_index);
    const auto *frame = ComposedFrameWhiteBox::prepared_frame(effect);
    HS_EXPECT_TRUE(frame != nullptr);
    if (!frame)
      return;
    for (int x = 0; x < 288; x += 18) {
      const auto shader = FX::prepare_column_shader(*frame, x);
      if (!shader.shared)
        continue;
      for (int y = 0; y < 144; y += 18) {
        const auto view = math::pixel_to_vector<288, 144>(x, y);
        const auto expected = FX::shade(view, *frame);
        const auto actual = staged_shared(view, *frame);
        HS_EXPECT_EQ(actual.color, expected.color);
        HS_EXPECT_EQ(actual.alpha, expected.alpha);
        const auto column = shader(math::TrigLUT<288, 144>::sin_phi[y],
                                   math::TrigLUT<288, 144>::cos_phi[y]);
        HS_EXPECT_EQ(column.color, actual.color);
        HS_EXPECT_EQ(column.alpha, actual.alpha);
      }
    }
  }
}

/** @brief Shared-column colors match canonical shades at the effects test tier. */
inline void test_ash_cloud_shared_column_qualification() {
  using namespace ashcloud_shared_tests;
  const int FRAMES = effects_full_suite() ? 600 : 16;
  constexpr int COLUMN_STRIDE = 18;
  reset_globals();
  pin_frame_clock(0);
  FX effect;
  effect.init();
  uint64_t samples = 0, sum = 0, mismatches = 0;
  int maximum_rgb = 0, maximum_premultiplied = 0;
  float maximum_alpha = 0.0f;
  for (int frame_index = 1; frame_index <= FRAMES; ++frame_index) {
    draw_pinned_frame(effect, frame_index);
    const auto *frame = ComposedFrameWhiteBox::prepared_frame(effect);
    HS_EXPECT_TRUE(frame != nullptr);
    if (!frame)
      return;
    for (int x = 0; x < 288; x += COLUMN_STRIDE) {
      const auto shader = FX::prepare_column_shader(*frame, x);
      if (!shader.shared)
        continue;
      for (int y = 0; y < 144; ++y) {
        const float sine = math::TrigLUT<288, 144>::sin_phi[y];
        const float cosine = math::TrigLUT<288, 144>::cos_phi[y];
        const auto view = math::pixel_to_vector<288, 144>(x, y);
        const auto expected_value = FX::shade(view, *frame);
        const auto actual_value = shader(sine, cosine);
        mismatches += actual_value.color != expected_value.color ||
                      bits(actual_value.alpha) != bits(expected_value.alpha);
        const Pixel expected_premultiplied_value =
            expected_value.color * expected_value.alpha;
        const Pixel actual_premultiplied_value =
            actual_value.color * actual_value.alpha;
        maximum_rgb = std::max(
            maximum_rgb,
            int(max_channel_gap(actual_value.color, expected_value.color)));
        maximum_premultiplied =
            std::max(maximum_premultiplied,
                     int(max_channel_gap(actual_premultiplied_value,
                                         expected_premultiplied_value)));
        sum += channel_gap_sum(actual_value.color, expected_value.color);
        maximum_alpha = fold_worst(
            maximum_alpha, fabsf(expected_value.alpha - actual_value.alpha));
        ++samples;
      }
    }
  }
  const uint64_t SAMPLED =
      static_cast<uint64_t>(FRAMES) * (288 / COLUMN_STRIDE) * 144;
  HS_EXPECT_GE(samples, SAMPLED * 9 / 10);
#if defined(HS_TEST_FAST_MATH)
  HS_EXPECT_LE(maximum_rgb, 16);
  HS_EXPECT_LE(maximum_premultiplied, 8);
  HS_EXPECT_LE(maximum_alpha, 1e-5f);
#else
  HS_EXPECT_EQ(mismatches, uint64_t{0});
  HS_EXPECT_EQ(maximum_rgb, 0);
  HS_EXPECT_EQ(maximum_premultiplied, 0);
  HS_EXPECT_EQ(maximum_alpha, 0.0f);
#endif
  std::printf(
      "  AshCloud shared frames=%d samples=%llu mismatches=%llu RGB max=%d mean=%.9g premultiplied=%d alpha=%.9g\n",
      FRAMES, static_cast<unsigned long long>(samples),
      static_cast<unsigned long long>(mismatches), maximum_rgb,
      double(sum) / (samples * 3), maximum_premultiplied,
      double(maximum_alpha));
}

/** @brief Shared hue matches canonical shading without paired chamber patches. */
inline void test_ash_cloud_shared_hue_uncached() {
  using namespace ashcloud_shared_tests;
  using Lut = math::TrigLUT<288, 144>;
  reset_globals();
  pin_frame_clock(0);
  FX effect;
  effect.init();
  draw_pinned_frame(effect, 1);
  draw_pinned_frame(effect, 2);
  const auto *current = ComposedFrameWhiteBox::prepared_frame(effect);
  HS_EXPECT_TRUE(current != nullptr);
  if (!current)
    return;
  HS_EXPECT_TRUE(FX::prepare_column_shader(*current, 0).cached_noise_path);
  for (int mode = 0; mode < 3; ++mode) {
    HS_CONTEXT("hue mode", mode);
    FX::Frame frame(current->ctx);
    if (mode == 0)
      std::get<NOISE_HUE>(frame.prepared).noise_previous = nullptr;
    if (mode == 1)
      std::get<NOISE_HUE>(frame.prepared).enabled = false;
    if (mode == 2) {
      std::get<NOISE_HUE>(frame.prepared) =
          std::get<NOISE_HUE>(current->prepared);
      std::get<PATH_HUE>(frame.prepared).enabled = false;
    }
    for (int x = 0; x < 288; x += 18) {
      const auto shader = FX::prepare_column_shader(frame, x);
      HS_EXPECT_TRUE(shader.shared);
      HS_EXPECT_FALSE(shader.cached_noise_path);
      for (int y = 0; y < 144; ++y) {
        const auto expected =
            FX::shade(math::pixel_to_vector<288, 144>(x, y), frame);
        const auto actual = shader(Lut::sin_phi[y], Lut::cos_phi[y]);
#if defined(HS_TEST_FAST_MATH)
        HS_EXPECT_LE(max_channel_gap(actual.color, expected.color),
                     uint16_t{16});
        HS_EXPECT_LE(max_channel_gap(actual.color * actual.alpha,
                                     expected.color * expected.alpha),
                     uint16_t{8});
        HS_EXPECT_LE(fabsf(actual.alpha - expected.alpha), 1e-5f);
#else
        HS_EXPECT_EQ(actual.color, expected.color);
        HS_EXPECT_EQ(bits(actual.alpha), bits(expected.alpha));
#endif
      }
    }
  }
}

/** @brief Endpoints, unready color caches and lightness layers select the canonical shader exactly. */
inline void test_ash_cloud_shared_column_fallbacks() {
  using namespace ashcloud_shared_tests;
  reset_globals();
  pin_frame_clock(0);
  FX effect;
  effect.init();
  for (int frame_index = 1; frame_index <= 2; ++frame_index) {
    draw_pinned_frame(effect, frame_index);
  }
  const auto *current = ComposedFrameWhiteBox::prepared_frame(effect);
  HS_EXPECT_TRUE(current != nullptr);
  if (!current)
    return;
  HS_EXPECT_TRUE(FX::prepare_column_shader(*current, 0).shared);
  for (int mode = 0; mode < 9; ++mode) {
    HS_CONTEXT("fallback mode", mode);
    FX::Frame frame(current->ctx);
    auto &base = std::get<PALETTE>(frame.prepared);
    if (mode == 0)
      frame.ctx.temporal.fraction = base.fraction = 0.0f;
    if (mode == 1)
      frame.ctx.temporal.fraction = base.fraction = 1.0f;
    if (mode == 2)
      base.lab.low = nullptr;
    if (mode == 3)
      base.lab.rgb_low = nullptr;
    if (mode == 4)
      base.lab.rgb_high = nullptr;
    if (mode == 5)
      std::get<NOISE_HUE>(frame.prepared).ready = false;
    if (mode == 6)
      std::get<PATH_HUE>(frame.prepared).ready = false;
    const auto lift = [](auto &layer) {
      layer.enabled = true;
      layer.mechanic = {ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT,
                        0.5f};
    };
    if (mode == 7)
      lift(std::get<NOISE_HUE>(frame.prepared));
    if (mode == 8)
      lift(std::get<PATH_HUE>(frame.prepared));
    for (int x = 0; x < 288; x += 18) {
      const auto shader = FX::prepare_column_shader(frame, x);
      HS_EXPECT_FALSE(shader.shared);
      for (int y = 0; y < 144; ++y) {
        const float sine = math::TrigLUT<288, 144>::sin_phi[y];
        const float cosine = math::TrigLUT<288, 144>::cos_phi[y];
        const auto expected =
            FX::shade(math::pixel_to_vector<288, 144>(x, y), frame);
        const auto actual = shader(sine, cosine);
        HS_EXPECT_EQ(actual.color, expected.color);
        HS_EXPECT_EQ(bits(actual.alpha), bits(expected.alpha));
      }
    }
  }
}

/** @brief Composed curl qualifies the unit default generator before pixel work. */
inline void test_composed_default_gradient_preparation() {
  const auto expect_displacement = [](const auto &actual,
                                      const auto &expected) {
#if defined(HS_TEST_FAST_MATH)
    HS_EXPECT_VEC(actual.sphere, expected.sphere, 1e-6f);
    HS_EXPECT_NEAR(actual.path_length, expected.path_length, 1e-6f);
#else
    HS_EXPECT_EQ(actual.sphere.x, expected.sphere.x);
    HS_EXPECT_EQ(actual.sphere.y, expected.sphere.y);
    HS_EXPECT_EQ(actual.sphere.z, expected.sphere.z);
    HS_EXPECT_EQ(actual.path_length, expected.path_length);
#endif
  };
  using FX = AshCloud<effects_tests::SMALL_W, effects_tests::SMALL_H>;
  using Provider =
      Pullback::SurfaceProvider<typename FX::Binding,
                                Pullback::SurfaceNoiseParams, true>;
  using DefaultPolicy =
      typename Pullback::SurfacePolicyFor<Pullback::SurfaceNoiseParams,
                                          typename FX::Binding, true>::Type;
  using Policy =
      Pullback::Surface::CurlNoise<Provider, math::NoiseBasis::SIMPLEX,
                                   AshCloudInlineEuler,
                                   math::TangentLimit::SMOOTH>;
  static_assert(Policy::INLINE_UNIT_GRADIENT);
  static_assert(!DefaultPolicy::INLINE_UNIT_GRADIENT);
  static_assert(AshCloudInlineEuler::VALUE ==
                Pullback::Surface::Integrator::EULER);
  struct ForeignProvider : Provider {
    static auto prepare(const typename FX::FrameState &frame) {
      auto result = Provider::prepare(frame);
      result.unit_default_gradient = true;
      return result;
    }
  };
  using ForeignPolicy =
      Pullback::Surface::CurlNoise<ForeignProvider, math::NoiseBasis::SIMPLEX,
                                   AshCloudInlineEuler,
                                   math::TangentLimit::SMOOTH>;
  static_assert(!ForeignPolicy::OWNED_GRADIENT_PREPARE);
  reset_globals();
  FX effect;
  effect.init();
  auto frame = effect.frame_for_test();
  auto noise = *frame.resources.template get<"surface">().noise;
  frame.resources.template get<"surface">().noise = &noise;
  const auto &params = frame.params.template get<"surface">();
  for (int change = 0; change < 5; ++change) {
    noise.SetFrequency(1.0f);
    noise.SetRotationType3D(FastNoiseLite::RotationType3D_None);
    noise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
    if (change == 1)
      noise.SetFrequency(0.75f);
    if (change == 2)
      noise.SetFrequency(1.00000012f);
    if (change == 3)
      noise.SetRotationType3D(FastNoiseLite::RotationType3D_ImproveXYPlanes);
    if (change == 4)
      noise.SetNoiseType(FastNoiseLite::NoiseType_Perlin);
    const auto prepared = Provider::prepare(frame);
    HS_EXPECT_EQ(prepared.unit_default_gradient, change == 0);
    for (const auto &direction :
         {math::X_AXIS, math::Y_AXIS,
          math::Vector(-0.3f, 0.4f, -0.5f).normalized()}) {
      const auto expected = Pullback::Surface::curl_noise(
          direction, noise, math::NoiseBasis::SIMPLEX,
          Pullback::Surface::Integrator::EULER, math::TangentLimit::SMOOTH,
          params.scale, prepared.loop_offset, params.strength, true);
      const auto actual = Policy::apply(direction, frame, prepared);
      expect_displacement(actual, expected);
      const auto shared = DefaultPolicy::apply(direction, frame, prepared);
      expect_displacement(actual, shared);
      const auto foreign = ForeignPolicy::apply(
          direction, frame, ForeignProvider::prepare(frame));
      expect_displacement(foreign, expected);
    }
  }
}

} // namespace hs_test::composed_effect_tests
