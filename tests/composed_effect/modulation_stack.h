/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Ordered modulation-stack kernel equivalence tests.
 */

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <span>

#include "tests/composed_effect/context.h"

namespace hs_test::composed_effect_tests {

/** @brief A modulation layer with editable sources observes the affine distance. */
inline void test_modulation_stack_observes_warp_distance() {
  using namespace Pullback;
  using FX = RiverStones<SMALL_W, SMALL_H>;
  using Product = FX::RenderPipeline;
  using EditableLayer = Stage::Modulate<Color::Modulate<
      ModulationProvider<FX::Binding, "modulate2", Pattern::SourceKind::NOISE,
                         Pattern::Evaluation::DIRECT, true>>>;
  using Observer = decltype([]<size_t... I>(std::index_sequence<I...>) {
    return Pullback::Pipeline<FX::Binding, Product::StageAt<I>...,
                              EditableLayer>{};
  }(std::make_index_sequence<Product::STAGE_COUNT - 1>{}));
  static_assert(Observer::MODULATION_STACK &&
                !Observer::ELIDES_FINAL_WARP_PATH);
  reset_globals();
  FX effect;
  effect.init();
  auto state = effect.frame_for_test();
  state.resources.template get<"outer_warp">().phase = 0.125f;
  state.params.template get<"modulate">().modulation.enabled = false;
  state.params.template get<"modulate1">().modulation.enabled = false;
  auto &mask = state.params.template get<"modulate2">().modulation;
  mask.source = Pattern::SourceKind::DISPLACEMENT;
  mask.mechanic = {ColorModulation::Mechanic::OPACITY, 1.0f};
  mask.enabled = true;
  const auto frame = Observer::prepare(state);
  const auto column = Observer::bind_modulation_stack(frame);
  const auto scan =
      Observer::scan_evaluator([&]() -> const auto & { return column; });
  auto control = state;
  control.params.template get<"outer_warp">().path_length = 0;
  const auto stationary = Observer::prepare(control);
  mask.enabled = false;
  const auto unmasked = Observer::prepare(state);
  bool observed_distance = false;
  for (int x = 0; x < SMALL_W; x += 3) {
    const auto view = math::pixel_to_vector<SMALL_W, SMALL_H>(x, SMALL_H / 3);
    const auto expected = Observer::evaluate(view, frame.ctx, frame.prepared);
    const auto actual = Observer::shade(view, frame, column);
    HS_EXPECT_EQ(actual.color, expected.color);
    HS_EXPECT_EQ(actual.alpha, expected.alpha);
    for (int repeat = 0; repeat < 2; ++repeat) {
      const auto cached = Observer::shade(view, frame, scan());
      HS_EXPECT_EQ(cached.color, expected.color);
      HS_EXPECT_EQ(cached.alpha, expected.alpha);
    }
    const auto base = Observer::evaluate(view, unmasked.ctx, unmasked.prepared);
    const auto zero =
        Observer::evaluate(view, stationary.ctx, stationary.prepared);
    HS_EXPECT_NEAR(zero.alpha, 0.5f * base.alpha, 1e-6f);
    observed_distance |= actual.alpha > zero.alpha;
  }
  HS_EXPECT_TRUE(observed_distance);
}

/** @brief Applies the palette and ordered layers to one endpoint.
 * @param field Sample before coloring.
 * @param palette Palette endpoints and blend weight.
 * @param layers Modulation layers in application order.
 * @param previous Selects the retained endpoint.
 * @return Modulated sample before blending. */
inline Pullback::ColorSample ordered_endpoint(
    const Pullback::FieldSample &field,
    const Pullback::Color::TemporalGeneratedPaletteState &palette,
    std::span<const Pullback::Color::ModulationState *const> layers,
    bool previous) {
  auto sample = Pullback::Color::apply_generated_palette(
      field, previous ? palette.previous : palette.current);
  for (const auto *layer : layers)
    Pullback::Color::apply_modulation_in_place(sample, *layer, previous);
  return sample;
}

/** @brief Shades only the endpoints consumed by the temporal blend.
 * @param field Sample before coloring.
 * @param palette Palette endpoints and blend weight.
 * @param layers Modulation layers in application order.
 * @return Finished reference color. */
inline Color4 ordered_reference(
    const Pullback::FieldSample &field,
    const Pullback::Color::TemporalGeneratedPaletteState &palette,
    std::span<const Pullback::Color::ModulationState *const> layers) {
  const float fraction = palette.fraction;
  auto sample = ordered_endpoint(field, palette, layers, fraction <= 0.0f);
  if (fraction > 0.0f && fraction < 1.0f) {
    const auto previous = ordered_endpoint(field, palette, layers, true);
    Pullback::blend_color_samples_in_place(previous, sample, fraction);
  }
  return Pullback::finish_color_sample(sample);
}

/** @brief Ordered mechanics share samples of the same opaque endpoint. */
inline void test_modulation_stack_direct_sample_counts() {
  using namespace Pullback;
  using FX = RiverStones<SMALL_W, SMALL_H>;
  reset_globals();
  FX effect;
  effect.init();
  const auto frame = FX::RenderPipeline::prepare(effect.frame_for_test());
  auto palette = std::get<RIVER_STONES_PALETTE>(frame.prepared);
  palette.previous = palette.current;
  auto source = *std::get<RIVER_STONES_PALETTE + 1>(frame.prepared).current;
  static int samples;
  source.evaluate = [](const Modulation::Prepared &field,
                       const Pattern::SphereDirection &) {
    ++samples;
    return field.config.seed % 2 == 0 ? -0.8f : 0.35f;
  };
  auto distinct = source;
  ++distinct.config.seed;
  const FieldSample field{0.47f, 0.61f, math::Z_AXIS, 0.0f};
  Color::ModulationState hue{&source,
                             &source,
                             Pattern::SourceKind::NOISE,
                             {ColorModulation::Mechanic::HUE_ROTATION, 0.21f},
                             true};
  auto lift = hue;
  lift.mechanic = {ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT, 0.45f};
  auto mask = hue;
  mask.mechanic = {ColorModulation::Mechanic::OPACITY, 0.65f};
  const std::array<const Color::ModulationState *, 3> layers{&hue, &lift,
                                                             &mask};
  for (int change = 0; change < 3; ++change) {
    HS_CONTEXT("change", change);
    if (change == 1)
      mask.current = &distinct;
    if (change == 2)
      mask.enabled = false;
    for (float fraction : {0.0f, 0.37f, 1.0f}) {
      palette.fraction = fraction;
      const auto reference = ordered_reference(field, palette, layers);
      samples = 0;
      const Color::ModulationStack<3> stack(palette, true, layers);
      const auto actual = stack.shade(field);
      HS_EXPECT_EQ(samples, change == 1 && fraction > 0.0f ? 2 : 1);
      HS_EXPECT_EQ(actual.color, reference.color);
      HS_EXPECT_EQ(actual.alpha, reference.alpha);
    }
  }
}

/// The stack samples near-unit directions with the reference normalization.
inline void test_modulation_stack_near_unit_directions() {
  using namespace Pullback;
  using FX = RiverStones<SMALL_W, SMALL_H>;
  reset_globals();
  FX effect;
  effect.init();
  const auto frame = FX::RenderPipeline::prepare(effect.frame_for_test());
  const auto &palette = std::get<RIVER_STONES_PALETTE>(frame.prepared).current;

  static math::Vector sampled;
  Modulation::Prepared direct{};
  direct.evaluate = [](const Modulation::Prepared &,
                       const Pattern::SphereDirection &direction) {
    sampled = direction.value();
    return 0.5f + 0.25f * sampled.x + 0.125f * sampled.y + 0.0625f * sampled.z;
  };
  const Color::ModulationState mask{&direct,
                                    &direct,
                                    Pattern::SourceKind::NOISE,
                                    {ColorModulation::Mechanic::OPACITY, 0.75f},
                                    true};
  const Color::ModulationStack<1> stack(palette, {&mask});

  const auto compare = [&](const math::Vector &v, uint32_t norm_bits) {
    HS_CONTEXT("squared length bits", norm_bits);
#if !defined(HS_TEST_FAST_MATH)
    HS_EXPECT_EQ(bits(v.x * v.x + v.y * v.y + v.z * v.z), norm_bits);
#endif
    const FieldSample field{0.47f, 0.61f, v, 0.0f};
    auto expected = Color::apply_generated_palette(field, palette);
    Color::apply_modulation_in_place(expected, mask);
    const auto normalized = sampled;
    const auto reference = finish_color_sample(expected);
    sampled = {};
    const auto actual = stack.shade(field);
#if defined(HS_TEST_FAST_MATH)
    const auto compare_component = [](float actual, float expected) {
      constexpr float RELATIVE_TOLERANCE =
          4.0f * std::numeric_limits<float>::epsilon();
      HS_EXPECT_NEAR(actual, expected,
                     std::max(fabsf(expected) * RELATIVE_TOLERANCE,
                              std::numeric_limits<float>::min()));
    };
    compare_component(sampled.x, normalized.x);
    compare_component(sampled.y, normalized.y);
    compare_component(sampled.z, normalized.z);
    HS_EXPECT_NEAR(actual.alpha, reference.alpha, 1e-6f);
#else
    HS_EXPECT_EQ(bits(sampled.x), bits(normalized.x));
    HS_EXPECT_EQ(bits(sampled.y), bits(normalized.y));
    HS_EXPECT_EQ(bits(sampled.z), bits(normalized.z));
    HS_EXPECT_EQ(actual.alpha, reference.alpha);
#endif
    HS_EXPECT_EQ(actual.color, reference.color);
  };

  constexpr uint32_t ONE = std::bit_cast<uint32_t>(1.0f);
  constexpr float X = -std::bit_cast<float>(ONE - 32);
  for (uint32_t norm_bits = ONE - 32; norm_bits < ONE + 32; ++norm_bits)
    compare({X, sqrtf(std::bit_cast<float>(norm_bits) - X * X), 0x1p-25f},
            norm_bits);
  compare({-std::bit_cast<float>(ONE - 1), -0.0f,
           std::numeric_limits<float>::denorm_min()},
          ONE - 2);
}

/** @brief Only endpoints read by an active spatial mechanic require a source. */
inline void test_modulation_stack_required_endpoints() {
  using namespace Pullback;
  using FX = RiverStones<SMALL_W, SMALL_H>;
  reset_globals();
  FX effect;
  effect.init();
  const auto frame = FX::RenderPipeline::prepare(effect.frame_for_test());
  const auto base = std::get<RIVER_STONES_PALETTE>(frame.prepared).current;

  std::array<float, Pattern::SphereLutView::SIZE> linear;
  linear.fill(32.0f);
  Modulation::Prepared cube{}, direct{};
  cube.cube = {nullptr, true, linear.data()};
  cube.evaluate = Modulation::sample_cube;
  direct.evaluate = [](const Modulation::Prepared &,
                       const Pattern::SphereDirection &) { return -0.5f; };
  const Color::ModulationState disabled{
      nullptr,
      nullptr,
      Pattern::SourceKind::NOISE,
      {ColorModulation::Mechanic::HUE_ROTATION, 0.5f},
      false};
  const Color::ModulationState path{
      nullptr,
      nullptr,
      Pattern::SourceKind::DISPLACEMENT,
      {ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT, 0.2f},
      true};
  const FieldSample field{0.47f, 0.61f, math::Z_AXIS, 0.3f};

  for (float fraction : {0.0f, 0.37f, 1.0f}) {
    Color::TemporalGeneratedPaletteState palette{base, base, fraction};
    Color::ModulationState layer{&direct,
                                 &cube,
                                 Pattern::SourceKind::NOISE,
                                 {ColorModulation::Mechanic::OPACITY, 0.65f},
                                 true};
    if (fraction == 0.0f) {
      palette.current.palette = nullptr;
      layer.current = nullptr;
    }
    if (fraction == 1.0f) {
      palette.previous.palette = nullptr;
      layer.previous = nullptr;
    }
    const std::array<const Color::ModulationState *, 3> layers{&disabled, &path,
                                                               &layer};
    const auto reference = ordered_reference(field, palette, layers);
    const auto actual =
        Color::ModulationStack<3>(palette, true, layers).shade(field);
    HS_EXPECT_EQ(actual.color, reference.color);
    HS_EXPECT_EQ(actual.alpha, reference.alpha);
  }
}

/** @brief Editable byte cubes and layers sharing a temporal palette. */
struct ModulationCubeFixture : FreshGlobals {
  using FX = RiverStones<SMALL_W, SMALL_H>; ///< Resource owner.
  FX effect; ///< Source of the palette and modulation settings.
  /** @brief Prepared bindings for the editable layers. */
  const FX::RenderPipeline::Frame frame = [this] {
    effect.init();
    return FX::RenderPipeline::prepare(effect.frame_for_test());
  }();
  /// Palette shared across endpoints.
  Pullback::Color::TemporalGeneratedPaletteState palette =
      std::get<RIVER_STONES_PALETTE>(frame.prepared);
  /// Lightness layer.
  Pullback::Color::ModulationState lift =
      std::get<RIVER_STONES_PALETTE + 2>(frame.prepared);
  /// Opacity layer.
  Pullback::Color::ModulationState mask =
      std::get<RIVER_STONES_PALETTE + 3>(frame.prepared);
  Pullback::Modulation::Prepared retained = *mask.current; ///< Previous source.
  Pullback::Modulation::Prepared current = retained;       ///< Current source.
  /// Retained cube samples.
  std::array<int8_t, Pattern::SphereLutView::SIZE> first{};
  /// Current cube samples.
  std::array<int8_t, Pattern::SphereLutView::SIZE> second{};
  /// Sample on the positive Z face.
  const Pullback::FieldSample field{0.47f, 0.61f, math::Z_AXIS, 0.0f};

  /** @brief Binds both layers to the editable cubes. */
  ModulationCubeFixture() {
    palette.previous = palette.current;
    palette.fraction = 0.37f;
    retained.cube = {first.data(), true};
    current.cube = {second.data(), true};
    lift.previous = lift.current = mask.previous = &retained;
    mask.current = &current;
    lift.paired_cube_ready = mask.paired_cube_ready = true;
  }
};

/** @brief Independent byte cubes can differ at any one corner of a shared tap. */
inline void test_modulation_stack_cube_corners() {
  using namespace Pullback;
  ModulationCubeFixture f;
  const std::array<const Color::ModulationState *, 2> layers{&f.lift, &f.mask};
  const auto tap = Pattern::prepare_sphere_lut_sample(
      Pattern::SphereDirection::from_unit(f.field.sphere));
  constexpr int STRIDE = Pattern::SphereLutView::FACE_STEPS;
  for (int corner : {0, 1, STRIDE, STRIDE + 1}) {
    f.second.fill(0);
    f.second[tap.offset + corner] = 100;
    const auto a = ordered_endpoint(f.field, f.palette, layers, true);
    const auto b = ordered_endpoint(f.field, f.palette, layers, false);
    HS_EXPECT_TRUE(a.color.alpha != b.color.alpha);
    const auto expected = ordered_reference(f.field, f.palette, layers);
    const Color::ModulationStack<2> stack(f.palette, true, layers);
    const auto actual = stack.shade(f.field);
    HS_EXPECT_EQ(actual.color, expected.color);
    HS_EXPECT_EQ(actual.alpha, expected.alpha);
  }
}

/** @brief Shared cube taps preserve signed samples in every layer order. */
inline void test_modulation_stack_shared_cube_layer_orders() {
  using namespace Pullback;
  ModulationCubeFixture f;
  f.first.fill(-110);
  f.second.fill(-110);
  f.lift.previous = &f.current;
  auto hue = f.mask;
  hue.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, 0.41f};
  hue.current = hue.previous = &f.current;
  const std::array<const Color::ModulationState *, 3> inputs{&f.lift, &f.mask,
                                                             &hue};
  std::array<unsigned, 3> order{0, 1, 2};
  do {
    const std::array<const Color::ModulationState *, 3> ordered{
        inputs[order[0]], inputs[order[1]], inputs[order[2]]};
    const auto expected = ordered_reference(f.field, f.palette, ordered);
    const auto actual =
        Color::ModulationStack<3>(f.palette, true, ordered).shade(f.field);
    HS_EXPECT_EQ(actual.color, expected.color);
    HS_EXPECT_EQ(actual.alpha, expected.alpha);
  } while (std::next_permutation(order.begin(), order.end()));
}

/** @brief Repeated mechanics accumulate at each endpoint before blending. */
inline void test_modulation_stack_repeated_mechanics() {
  using namespace Pullback;
  ModulationCubeFixture f;
  const std::array<const Color::ModulationState *, 2> layers{&f.lift, &f.mask};
  std::array<int8_t, Pattern::SphereLutView::SIZE> third{}, fourth{};
  third.fill(85);
  fourth.fill(-45);
  f.first.fill(105);
  f.second.fill(-80);
  auto other_retained = f.retained, other_current = f.current;
  other_retained.cube = {third.data(), true};
  other_current.cube = {fourth.data(), true};
  f.lift.current = &f.current;
  f.mask.previous = &other_retained;
  f.mask.current = &other_current;
  const auto compare_repeated = [&]<ColorModulation::Mechanic M>() {
    constexpr Color::LayerLayout KIND{Color::LayerSampling::BYTE_CUBE, M};
    f.lift.mechanic = {M, 0.6f};
    f.mask.mechanic = {M, 0.4f};
    const auto stack =
        Color::ModulationStack<2, KIND, KIND>(f.palette, true, layers);
    const auto expected = ordered_reference(f.field, f.palette, layers);
    const auto actual = stack.shade(f.field);
    HS_EXPECT_EQ(actual.color, expected.color);
    HS_EXPECT_EQ(actual.alpha, expected.alpha);
  };
  compare_repeated
      .template operator()<ColorModulation::Mechanic::HUE_ROTATION>();
  compare_repeated.template
  operator()<ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT>();
  compare_repeated.template operator()<ColorModulation::Mechanic::OPACITY>();
}

/** @brief Direct and displacement layouts match the ordered kernel at both endpoints. */
inline void test_modulation_stack_direct_or_path() {
  using namespace Pullback;
  using FX = RiverStones<SMALL_W, SMALL_H>;
  using M = ColorModulation::Mechanic;
  reset_globals();
  FX effect;
  effect.init();
  const auto frame = FX::RenderPipeline::prepare(effect.frame_for_test());
  auto palette = std::get<RIVER_STONES_PALETTE>(frame.prepared);
  palette.previous = palette.current;
  auto direct = std::get<RIVER_STONES_PALETTE + 1>(frame.prepared);
  auto cube = std::get<RIVER_STONES_PALETTE + 2>(frame.prepared);
  auto previous = *cube.current;
  auto current = previous;
  std::array<int8_t, Pattern::SphereLutView::SIZE> a{}, b{};
  a.fill(-95);
  b.fill(61);
  previous.cube = {a.data(), true};
  current.cube = {b.data(), true};
  cube.previous = &previous;
  cube.current = &current;
  auto compare = [&]<M First, M Second, bool PathFirst>() {
    constexpr Color::LayerLayout MIXED{Color::LayerSampling::DIRECT_OR_PATH,
                                       First};
    constexpr Color::LayerLayout BAKED{Color::LayerSampling::BYTE_CUBE, Second};
    const std::array<const Color::ModulationState *, 2> layers =
        PathFirst
            ? std::array<const Color::ModulationState *, 2>{&direct, &cube}
            : std::array<const Color::ModulationState *, 2>{&cube, &direct};
    direct.mechanic = {First, First == M::HUE_ROTATION ? 2.0f : 0.75f};
    cube.mechanic = {Second, 0.63f};
    for (const auto source :
         {Pattern::SourceKind::NOISE, Pattern::SourceKind::DISPLACEMENT}) {
      direct.source = source;
      for (float fraction : {0.0f, 0.43f, 1.0f}) {
        palette.fraction = fraction;
        const Color::ModulationStack<2, PathFirst ? MIXED : BAKED,
                                     PathFirst ? BAKED : MIXED>
            typed(palette, true, layers);
        const Color::ModulationStack<2> ordered(palette, true, layers);
        for (float path : {0.0f, 0.25f, 1.0f, 2.8f}) {
          const FieldSample field{0.47f, 0.61f, math::Z_AXIS, path};
          const auto expected = ordered.shade(field);
          const auto actual = typed.shade(field);
          HS_EXPECT_EQ(actual.color, expected.color);
          HS_EXPECT_EQ(actual.alpha, expected.alpha);
        }
      }
    }
  };
  compare
      .template operator()<M::HUE_ROTATION, M::POSITIVE_LIGHTNESS_LIFT, true>();
  compare.template
  operator()<M::POSITIVE_LIGHTNESS_LIFT, M::POSITIVE_LIGHTNESS_LIFT, false>();
  compare.template operator()<M::OPACITY, M::OPACITY, true>();
}

/** @brief Typed spatial layouts preserve the opacity blend with displacement. */
inline void test_modulation_stack_spatial_path_mix() {
  using namespace Pullback;
  using FX = RiverStones<SMALL_W, SMALL_H>;
  using M = ColorModulation::Mechanic;
  reset_globals();
  FX effect;
  effect.init();
  const auto frame = FX::RenderPipeline::prepare(effect.frame_for_test());
  auto palette = std::get<RIVER_STONES_PALETTE>(frame.prepared);
  palette.previous = palette.current;
  palette.fraction = 1.0f;
  auto direct = std::get<RIVER_STONES_PALETTE + 1>(frame.prepared);
  auto cube = std::get<RIVER_STONES_PALETTE + 2>(frame.prepared);
  auto prepared = *cube.current;
  std::array<int8_t, Pattern::SphereLutView::SIZE> bytes{};
  bytes.fill(61);
  prepared.cube = {bytes.data(), true};
  cube.previous = cube.current = &prepared;

  const auto compare =
      [&]<Color::LayerSampling Sampling>(Color::ModulationState layer) {
        constexpr Color::LayerLayout LAYOUT{Sampling, M::OPACITY};
        layer.enabled = true;
        layer.mechanic = {M::OPACITY, 1.0f};
        layer.path_mix = {0.6f, 0.8f, 0.7f, false};
        const Color::ModulationStack<1, LAYOUT> typed(palette, true, {&layer});
        const Color::ModulationStack<1> ordered(palette, true, {&layer});
        const FieldSample start{0.47f, 0.61f, math::Z_AXIS, 0.0f};
        const FieldSample end{0.47f, 0.61f, math::Z_AXIS, 1.0f};
        const auto expected_start = ordered.shade(start);
        const auto expected_end = ordered.shade(end);
        HS_EXPECT_GT(expected_end.alpha, expected_start.alpha);
        const auto actual_start = typed.shade(start);
        const auto actual_end = typed.shade(end);
        HS_EXPECT_EQ(actual_start.color, expected_start.color);
        HS_EXPECT_EQ(actual_start.alpha, expected_start.alpha);
        HS_EXPECT_EQ(actual_end.color, expected_end.color);
        HS_EXPECT_EQ(actual_end.alpha, expected_end.alpha);
      };
  compare.template operator()<Color::LayerSampling::DIRECT>(direct);
  compare.template operator()<Color::LayerSampling::BYTE_CUBE>(cube);
}

} // namespace hs_test::composed_effect_tests
