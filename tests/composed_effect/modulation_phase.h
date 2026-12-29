/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Modulation stacks and column-phase equivalence tests.
 */

#include "tests/composed_effect/context.h"

namespace hs_test::composed_effect_tests {

/** @brief Two independently clocked baked modulation layers. */
struct StackedModulationSpec : Pullback::Spec {
  static constexpr auto TEMPORAL = Pullback::TemporalPolicy::phase();
  static constexpr auto PROJECTION_MOTION = Pullback::ProjectionMotion::STATIC;
  /** @brief Typed stage sequence evaluated by the probe.
   * @tparam B Pipeline binding.
   */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Rotate<Pullback::OuterCameraProvider<B>>,
      Pullback::Stage::Project<typename Pullback::ProjectionPolicyFor<
          Pullback::ProjectionKind::STEREOGRAPHIC, B>::Type>,
      Pullback::Stage::Sample<typename Pullback::SourcePolicyFor<
                                  Pullback::GridSourceParams, B>::Type,
                              Pullback::Weight::Projection,
                              Pullback::ProjectionCoverage::Weight>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulation", Pattern::SourceKind::NOISE>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "second", Pattern::SourceKind::NOISE>>>>;
};
/** @brief Exact resource ownership for independently authored color layers. */
struct StackedModulationProbe
    : Pullback::ComposedEffect<96, 20, StackedModulationProbe,
                               StackedModulationSpec> {
  /** @brief Composed-effect base supplying the runtime resources. */
  using Base = Pullback::ComposedEffect<96, 20, StackedModulationProbe,
                                        StackedModulationSpec>;
  /** @brief Stable identifiers exported for the probe presets. */
  static constexpr std::array<std::string_view, 1> PRESET_IDS{"stack"};
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
  /** @brief Builds the initial controls of the probe.
   * @return Initial parameter block.
   */
  static constexpr Params initial_params() {
    Params value;
    auto &a = value.template get<"modulation">().modulation;
    auto &b = value.template get<"second">().modulation;
    a.mechanic.amount = 0.25f;
    a.noise.speed = 0.001f;
    b.mechanic = {ColorModulation::Mechanic::OPACITY, 0.8f};
    b.noise.speed = -0.0005f;
    b.seed = 811;
    return value;
  }
  /** @brief Binds the probe choreography customizations.
   * @return Type-only list of choreography bindings.
   */
  static consteval auto choreography_hooks() {
    return Base::choreography_hooks()
        .template extend<
            StackedModulationProbe,
            Control::HookBinding<Control::ChoreographyHook::INITIAL_PARAMS,
                                 &StackedModulationProbe::initial_params>>();
  }
};

/** @brief Each baked modulation retains its own immutable cube and source clock. */
inline void test_temporal_stacked_modulation_resources() {
  reset_globals();
  StackedModulationProbe effect;
  effect.init();
  HS_EXPECT_TRUE(effect.getParameters().find("modulation.Modulation Amount") !=
                 nullptr);
  HS_EXPECT_TRUE(effect.getParameters().find("second.Modulation Amount") !=
                 nullptr);
  run_frames(effect, 1);
  const auto current = effect.frame_for_test();
  const auto *a = current.resources.template get<"modulation">().modulation;
  const auto *b = current.resources.template get<"second">().modulation;
  HS_EXPECT_TRUE(a != b);
  HS_EXPECT_TRUE(a->cube.data != b->cube.data);
  HS_EXPECT_NEAR(a->state.phase.phase_turns, 0.001f, 1e-7f);
  HS_EXPECT_NEAR(b->state.phase.phase_turns, 0.9995f, 1e-7f);
  ComposedHistory<StackedModulationProbe> history;
  history.capture(current, persistent_arena);
  const auto *old_a =
      history.previous.resources.template get<"modulation">().modulation;
  const auto *old_b =
      history.previous.resources.template get<"second">().modulation;
  HS_EXPECT_TRUE(old_a->cube.data != old_b->cube.data);
  HS_EXPECT_TRUE(old_a->cube.data != a->cube.data);
  HS_EXPECT_TRUE(old_b->cube.data != b->cube.data);
  const auto direction =
      Pattern::SphereDirection::from(math::Vector(0.3f, 0.8f, 0.2f));
  const float a_value = Pullback::Modulation::sample(*a, direction);
  const float b_value = Pullback::Modulation::sample(*b, direction);
  HS_EXPECT_TRUE(a_value != b_value);
  const auto before =
      StackedModulationProbe::RenderPipeline::prepare(history.previous);
  const auto pixel_before = StackedModulationProbe::shade(
      math::Vector(0.3f, 0.8f, 0.2f).normalized(), before);
  run_frames(effect, 4);
  HS_EXPECT_EQ(Pullback::Modulation::sample(*old_a, direction), a_value);
  HS_EXPECT_EQ(Pullback::Modulation::sample(*old_b, direction), b_value);
  const auto after =
      StackedModulationProbe::RenderPipeline::prepare(history.previous);
  const auto pixel_after = StackedModulationProbe::shade(
      math::Vector(0.3f, 0.8f, 0.2f).normalized(), after);
  HS_EXPECT_EQ(pixel_before.color, pixel_after.color);
  HS_EXPECT_NEAR(pixel_before.alpha, pixel_after.alpha, 0.0f);
}

/** @brief Millefiori samples stable analytic grid phases along the shortest arc. */
inline void test_millefiori_column_color_phase() {
  using namespace Pullback;
  using FX = Millefiori<SMALL_W, SMALL_H>;
  using Provider = ModulationProvider<typename FX::Binding, "field",
                                      Pattern::SourceKind::SPHERE_SMOOTH_GRID,
                                      Pattern::Evaluation::DIRECT>;
  reset_globals();
  FX effect;
  effect.init();
  auto from = effect.frame_for_test();
  auto to = from;
  auto config = from.params.template get<"field">().modulation;
  config.enabled = true;
  config.mechanic = {ColorModulation::Mechanic::POSITIVE_LIGHTNESS_LIFT, 0.35f};
  config.grid.axis = math::Y_AXIS;
  config.grid.axis_b = math::X_AXIS;
  config.grid.frequency = 3.0f;
  config.grid.frequency_b = 2.0f;
  config.grid.offset = 0.0f;
  config.grid.offset_b = 0.25f;
  Modulation::Resources<false> previous, current;
  bind_modulation_endpoints<"field">(from, to, config, previous, current, 0.99f,
                                     0.01f);
  for (float fraction : {0.0f, 0.25f, 0.5f, 0.75f, 1.0f}) {
    const auto column = FrameInterval(from, to).at(fraction);
    const auto prepared = Provider::prepare(column);
    HS_EXPECT_EQ(prepared.ready, fraction > 0.0f && fraction < 1.0f);
    if (!prepared.ready)
      continue;
    HS_EXPECT_NEAR(prepared.grid.a.phase_turns, 0.99f + 0.02f * fraction,
                   1e-7f);
    HS_EXPECT_NEAR(prepared.grid.b.phase_turns, 0.24f + 0.02f * fraction,
                   1e-7f);
    for (const auto &direction :
         {math::X_AXIS, math::Y_AXIS, math::Z_AXIS,
          math::Vector(0.3f, 0.4f, 0.5f).normalized()}) {
      const auto admitted = Pattern::SphereDirection::admit(direction).value();
      const float a = math::sinf_0_2pi(
          math::TWO_PI_F *
          math::wrap_t(3.0f * admitted.y + 0.99f + 0.02f * fraction));
      const float b = math::sinf_0_2pi(
          math::TWO_PI_F *
          math::wrap_t(2.0f * admitted.x + 0.24f + 0.02f * fraction));
      ColorSample sample{Color4(Pixel(2000, 4000, 6000), 0.37f),
                         {0.5f, 0.7f, direction, 2.0f}};
      Color::Modulate<Provider>::apply_phase_in_place(sample, column, prepared);
      HS_EXPECT_NEAR(sample.pending_lift, 0.35f * fmaxf(0.0f, a * b), 1e-6f);
      HS_EXPECT_EQ(sample.color.alpha, 0.37f);
    }
  }
  for (int change = 0; change < 8; ++change) {
    HS_CONTEXT("change", change);
    auto changed = to;
    auto &recipe = changed.params.template get<"field">().modulation;
    if (change == 0)
      recipe.grid.frequency += 0.1f;
    if (change == 1)
      recipe.grid.axis = math::Z_AXIS;
    if (change == 2)
      recipe.grid.offset_b += 0.1f;
    if (change == 3)
      recipe.grid.speed += 0.1f;
    if (change == 4)
      recipe.enabled = !recipe.enabled;
    if (change == 5)
      recipe.mechanic.kind = ColorModulation::Mechanic::HUE_ROTATION;
    if (change == 6)
      recipe.source = Pattern::SourceKind::DISPLACEMENT;
    if (change == 7)
      recipe.evaluation = Pattern::Evaluation::BAKED_CUBE;
    const auto column = FrameInterval(from, changed).at(0.5f);
    HS_EXPECT_FALSE(column.temporal.phase_compatible);
    HS_EXPECT_FALSE(Provider::prepare(column).ready);
  }
}

/** @brief Builds an axial column-phase recipe.
 * @param source Axial source kind.
 * @param evaluation Spatial evaluation strategy.
 * @return Enabled hue-rotation recipe. */
inline Pullback::Modulation::Config
axial_recipe(Pattern::SourceKind source, Pattern::Evaluation evaluation) {
  Pullback::Modulation::Config config;
  config.enabled = true;
  config.source = source;
  config.evaluation = evaluation;
  config.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, 0.35f};
  config.sine = {math::Vector(0.36f, 0.48f, 0.8f), 1.5f, 0.21f, 0.0f};
  config.interference.axis = math::Y_AXIS;
  config.interference.axis_b = math::X_AXIS;
  config.interference.frequency = 1.25f;
  config.interference.frequency_b = 2.0f;
  config.interference.offset_b = 0.37f;
  config.grid.axis = math::Z_AXIS;
  config.grid.axis_b = math::X_AXIS;
  config.grid.frequency = 1.25f;
  config.grid.frequency_b = 0.75f;
  config.grid.offset_b = 0.37f;
  return config;
}

/** @brief Temporal pipeline whose only modulation family is one source layout.
 * @tparam Source Family source capability.
 * @tparam Evaluation Family evaluation. */
template <Pattern::SourceKind Source, Pattern::Evaluation Evaluation>
struct AxialPhaseSpec : Pullback::Spec {
  static constexpr auto PROJECTION_MOTION = Pullback::ProjectionMotion::STATIC;
  static constexpr auto TEMPORAL = Pullback::TemporalPolicy::phase();
  /** @brief Typed stage sequence evaluated by the probe.
   * @tparam B Pipeline binding.
   */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Rotate<Pullback::OuterCameraProvider<B>>,
      Pullback::Stage::Project<typename Pullback::ProjectionPolicyFor<
          Pullback::ProjectionKind::STEREOGRAPHIC, B>::Type>,
      Pullback::Stage::Sample<typename Pullback::SourcePolicyFor<
          Pullback::GridSourceParams, B>::Type>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>,
      Pullback::Stage::Modulate<Pullback::Color::Modulate<
          Pullback::ModulationProvider<B, "field", Source, Evaluation>>>>;
};

/** @brief Composed effect around `AxialPhaseSpec`.
 * @tparam Source Family source capability.
 * @tparam Evaluation Family evaluation. */
template <Pattern::SourceKind Source, Pattern::Evaluation Evaluation>
struct AxialPhaseProbe
    : Pullback::ComposedEffect<SMALL_W, SMALL_H,
                               AxialPhaseProbe<Source, Evaluation>,
                               AxialPhaseSpec<Source, Evaluation>,
                               Control::HookOwnership::INHERITED> {
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 600;
};

/** @brief Interference and baked axial sources evaluate their recipe at the
 * column-time clock rather than blending endpoint outputs. */
inline void test_axial_sources_column_phase() {
  using namespace Pullback;
  const auto check = [&]<Pattern::SourceKind Source,
                         Pattern::Evaluation Evaluation>() {
    using FX = AxialPhaseProbe<Source, Evaluation>;
    using Provider =
        ModulationProvider<typename FX::Binding, "field", Source, Evaluation>;
    constexpr bool BAKED = Evaluation == Pattern::Evaluation::BAKED_CUBE;
    HS_CONTEXT("source / baked", static_cast<int>(Source), int(BAKED));
    reset_globals();
    FX effect;
    effect.init();
    auto from = effect.frame_for_test();
    auto to = from;
    const auto config = axial_recipe(Source, Evaluation);
    HS_EXPECT_TRUE(Modulation::valid(config));
    std::conditional_t<BAKED, Modulation::BakedResources<>,
                       Modulation::Resources<false>>
        previous, current;
    constexpr float PHASE_FROM = 0.99f, PHASE_TO = 0.01f;
    bind_modulation_endpoints<"field">(from, to, config, previous, current,
                                       PHASE_FROM, PHASE_TO);
    auto direct = config;
    direct.evaluation = Pattern::Evaluation::DIRECT;
    for (float fraction : {0.25f, 0.5f, 0.75f}) {
      const auto column = FrameInterval(from, to).at(fraction);
      HS_EXPECT_TRUE(column.temporal.phase_compatible);
      const auto prepared = Provider::prepare(column);
      HS_EXPECT_TRUE(prepared.ready);
      if (!prepared.ready)
        continue;
      Modulation::Resources<false> reference;
      const auto &exact = prepare_column_reference(
          reference, direct, PHASE_FROM, PHASE_TO, fraction);
      for (const auto &direction :
           {math::X_AXIS, math::Y_AXIS, math::Z_AXIS,
            math::Vector(0.3f, 0.4f, 0.5f).normalized(),
            math::Vector(-0.7f, 0.2f, -0.4f).normalized()}) {
        PhaseScratch scratch;
        const FieldSample field{0.5f, 0.7f, direction, 0.0f};
        HS_EXPECT_NEAR(Color::Modulate<Provider>::sample_phase_scalar(
                           field, prepared, scratch),
                       Modulation::sample(
                           exact, Pattern::SphereDirection::admit(direction)),
                       2e-5f);
      }
    }
    auto changed = to;
    if constexpr (Source == Pattern::SourceKind::SPHERE_INTERFERENCE)
      changed.params.template get<"field">().modulation.interference.offset_b +=
          0.1f;
    else if constexpr (Source == Pattern::SourceKind::SPHERE_SMOOTH_GRID)
      changed.params.template get<"field">().modulation.grid.frequency += 0.1f;
    else
      changed.params.template get<"field">().modulation.sine.offset += 0.1f;
    const auto column = FrameInterval(from, changed).at(0.5f);
    HS_EXPECT_FALSE(column.temporal.phase_compatible);
    HS_EXPECT_FALSE(Provider::prepare(column).ready);
  };
  check.template operator()<Pattern::SourceKind::SPHERE_INTERFERENCE,
                            Pattern::Evaluation::DIRECT>();
  check.template operator()<Pattern::SourceKind::SPHERE_INTERFERENCE,
                            Pattern::Evaluation::BAKED_CUBE>();
  check.template operator()<Pattern::SourceKind::DIRECTIONAL_SINE,
                            Pattern::Evaluation::BAKED_CUBE>();
  check.template operator()<Pattern::SourceKind::SPHERE_SMOOTH_GRID,
                            Pattern::Evaluation::BAKED_CUBE>();
}

/** @brief GridWorms samples its directional sine phase along the shortest arc
 * and rejects changed wave recipes. */
inline void test_grid_worms_sine_column_phase() {
  using namespace Pullback;
  using FX = GridWorms<SMALL_W, SMALL_H>;
  using Provider = ModulationProvider<typename FX::Binding, "modulation",
                                      Pattern::SourceKind::DIRECTIONAL_SINE,
                                      Pattern::Evaluation::DIRECT>;
  reset_globals();
  FX effect;
  effect.init();
  auto from = effect.frame_for_test();
  auto to = from;
  auto config = from.params.template get<"modulation">().modulation;
  HS_EXPECT_TRUE(config.source == Pattern::SourceKind::DIRECTIONAL_SINE);
  config.enabled = true;
  config.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, 0.35f};
  config.sine.axis = math::Z_AXIS;
  config.sine.frequency = 2.0f;
  config.sine.offset = 0.25f;
  Modulation::Resources<false> previous, current;
  bind_modulation_endpoints<"modulation">(from, to, config, previous, current,
                                          0.99f, 0.01f);
  HS_EXPECT_TRUE(Modulation::phase_compatible(config, config));
  for (const float fraction : {0.0f, 0.25f, 0.5f, 0.75f, 1.0f}) {
    const auto column = FrameInterval(from, to).at(fraction);
    const auto prepared = Provider::prepare(column);
    HS_EXPECT_EQ(prepared.ready, fraction > 0.0f && fraction < 1.0f);
    if (!prepared.ready)
      continue;
    HS_EXPECT_NEAR(prepared.grid.a.phase_turns, 0.24f + 0.02f * fraction,
                   1e-6f);
    for (const auto &direction :
         {math::X_AXIS, math::Y_AXIS, math::Z_AXIS,
          math::Vector(0.3f, 0.4f, 0.5f).normalized()}) {
      const auto admitted = Pattern::SphereDirection::admit(direction).value();
      const float scalar = math::sinf_0_2pi(
          math::TWO_PI_F *
          math::wrap_t(2.0f * admitted.z + 0.24f + 0.02f * fraction));
      ColorSample sample{Color4(Pixel(2000, 4000, 6000), 0.37f),
                         {0.5f, 0.7f, direction, 2.0f}};
      Color::Modulate<Provider>::apply_phase_in_place(sample, column, prepared);
      HS_EXPECT_NEAR(sample.pending_hue, math::wrap_t(0.35f * scalar), 1e-6f);
      HS_EXPECT_EQ(sample.color.alpha, 0.37f);
    }
  }
  for (int change = 0; change < 7; ++change) {
    HS_CONTEXT("change", change);
    auto changed = to;
    auto &recipe = changed.params.template get<"modulation">().modulation;
    if (change == 0)
      recipe.sine.frequency += 0.1f;
    if (change == 1)
      recipe.sine.axis = math::X_AXIS;
    if (change == 2)
      recipe.sine.offset += 0.1f;
    if (change == 3)
      recipe.sine.speed += 0.1f;
    if (change == 4)
      recipe.enabled = false;
    if (change == 5)
      recipe.mechanic.kind = ColorModulation::Mechanic::OPACITY;
    if (change == 6)
      recipe.source = Pattern::SourceKind::DISPLACEMENT;
    HS_EXPECT_FALSE(Modulation::phase_compatible(config, recipe));
    const auto column = FrameInterval(from, changed).at(0.5f);
    HS_EXPECT_FALSE(column.temporal.phase_compatible);
    HS_EXPECT_FALSE(Provider::prepare(column).ready);
  }
}

/** @brief Product column shaders match the canonical stage evaluator across an interval.
 * @tparam FX Composed effect with an eligible modulation stack.
 * @param from Retained endpoint.
 * @param to Current endpoint. */
template <typename FX>
inline void compare_modulation_columns(const typename FX::FrameState &from,
                                       const typename FX::FrameState &to) {
  using Pipeline = typename FX::RenderPipeline;
  static_assert(Pipeline::MODULATION_STACK);
  const Pullback::FrameInterval interval(from, to);
  for (float t : {0.0f, 0.19f, 0.5f, 0.92f, 1.0f}) {
    const auto frame = Pipeline::prepare(interval.at(t));
    for (int x = 0; x < SMALL_W; x += 7) {
      const auto shader = FX::column_shader(frame, x);
      for (int y = 0; y < SMALL_H; y += 3) {
        const auto view = math::pixel_to_vector<SMALL_W, SMALL_H>(x, y);
        const auto expected =
            Pipeline::evaluate(view, frame.ctx, frame.prepared);
        const auto actual = shader(view);
        HS_EXPECT_EQ(actual.color, expected.color);
        HS_EXPECT_EQ(actual.alpha, expected.alpha);
      }
    }
  }
}

/** @brief Authored and edited ordered layers preserve straight-alpha colors.
 * @tparam FX Promoted effect.
 * @tparam First First baked source key.
 * @tparam Second Second baked source key. */
template <typename FX, Pullback::ResourceKey First,
          Pullback::ResourceKey Second>
inline void check_product_modulation_columns() {
  using namespace Pullback;
  reset_globals();
  FX effect;
  effect.init();
  ComposedHistory<FX> history;
  history.capture(effect.frame_for_test(), persistent_arena);
  run_frames(effect, 1);
  auto from = history.previous;
  auto to = effect.frame_for_test();
  compare_modulation_columns<FX>(from, to);

  Modulation::Resources<true> old_first, new_first, old_second, new_second;
  const auto first = from.params.template get<First>().modulation;
  const auto second = from.params.template get<Second>().modulation;
  bind_modulation_endpoints<First>(from, to, first, old_first, new_first, 0.05f,
                                   0.55f);
  bind_modulation_endpoints<Second>(from, to, second, old_second, new_second,
                                    0.33f, 0.89f);
  HS_EXPECT_TRUE(std::memcmp(old_first.prepared.cube.data,
                             new_first.prepared.cube.data,
                             Pattern::SphereLutView::SIZE) != 0);
  HS_EXPECT_TRUE(std::memcmp(new_first.prepared.cube.data,
                             new_second.prepared.cube.data,
                             Pattern::SphereLutView::SIZE) != 0);
  BakedPaletteStorage alternate;
  alternate.bake(persistent_arena, Palettes::RICH_SUNSET);
  to.palette = &alternate.view();
  compare_modulation_columns<FX>(from, to);
  for (auto *state : {&from, &to}) {
    auto &color = state->params.template get<"color">();
    color.mapping_frequency = 2.0f;
    color.opacity_low = 0.25f;
  }
  compare_modulation_columns<FX>(from, to);
  from.params.template get<First>().modulation.mechanic.kind =
      to.params.template get<First>().modulation.mechanic.kind =
          ColorModulation::Mechanic::OPACITY;
  from.params.template get<Second>().modulation.mechanic.kind =
      to.params.template get<Second>().modulation.mechanic.kind =
          ColorModulation::Mechanic::HUE_ROTATION;
  to.params.template get<Second>().modulation.mechanic.amount = -0.8f;
  compare_modulation_columns<FX>(from, to);
  to.params.template get<First>().modulation.mechanic.amount = 0.0f;
  to.params.template get<Second>().modulation.enabled = false;
  compare_modulation_columns<FX>(from, to);
}

/** @brief Coupled endpoint mechanics preserve the authored colors. */
inline void test_river_stones_color_tail() {
  static_assert(
      !RiverStones<SMALL_W, SMALL_H>::RenderPipeline::ELIDES_FINAL_WARP_PATH);
  check_product_modulation_columns<RiverStones<SMALL_W, SMALL_H>, "modulate1",
                                   "modulate2">();
}

/** @brief RiverStones' spatial controls follow the active modulation source. */
inline void test_river_stones_modulation_controls() {
  reset_globals();
  RiverStones<SMALL_W, SMALL_H> effect;
  effect.init();
  for (size_t preset : {0u, 1u, 0u}) {
    HS_CONTEXT("preset", static_cast<int>(preset));
    HS_EXPECT_TRUE(effect.selectPreset(preset));
    const auto source = ComposedFrameWhiteBox::params(effect)
                            .template get<"modulate">()
                            .modulation.source;
    for (const char *name :
         {"modulate.Pattern Scale", "modulate.Pattern Speed"}) {
      const auto *control = effect.getParameters().find(name);
      HS_EXPECT(control != nullptr, name);
      if (control)
        HS_EXPECT_EQ(control->readonly,
                     source == Pattern::SourceKind::DISPLACEMENT);
    }
    const auto *amount =
        effect.getParameters().find("modulate.Modulation Amount");
    HS_EXPECT_TRUE(amount && !amount->readonly);
  }
}

/** @brief Both scheduled departures blend the authored noise and displacement hue contributions. */
inline void test_river_stones_modulation_morph() {
  using namespace Pullback;
  using FX = RiverStones<SMALL_W, SMALL_H>;
  using Pipeline = FX::RenderPipeline;
  using M = ColorModulation::Mechanic;
  constexpr Color::LayerLayout HUE{Color::LayerSampling::DIRECT_OR_PATH,
                                   M::HUE_ROTATION};
  constexpr Color::LayerLayout LIFT{Color::LayerSampling::BYTE_CUBE,
                                    M::POSITIVE_LIGHTNESS_LIFT};
  constexpr Color::LayerLayout OPACITY{Color::LayerSampling::BYTE_CUBE,
                                       M::OPACITY};
  reset_globals();
  pin_frame_clock(0);
  FX effect;
  effect.set_clip(0, 1, 0, 1);
  effect.init();
  const auto initial = effect.frame_for_test();
  HS_EXPECT_EQ(std::get<1>(Pipeline::prepare_stages(initial)).track_path,
               false);
  const math::Vector direction =
      Pattern::SphereDirection::admit({0.6f, -0.2f, 0.8f}).value();
  const auto noise = Modulation::sample(
      *initial.resources.template get<"modulate">().modulation,
      Pattern::SphereDirection::admit(direction));
  const float noise_amount = FX::preset(0)
                                 .params.template get<"modulate">()
                                 .modulation.mechanic.amount;
  const float path_amount = FX::preset(1)
                                .params.template get<"modulate">()
                                .modulation.mechanic.amount;
  int clock = 0;
  const auto draw = [&] { draw_pinned_frame(effect, ++clock); };
  for (size_t from : {0u, 1u}) {
    HS_CONTEXT("departing preset", static_cast<int>(from));
    while (effect.getPresetIndex() == from && clock < 2400)
      draw();
    const auto edge = std::get<Segue::Preset::Lerp>(FX::preset_departure(from));
    for (unsigned tick = 0; tick <= edge.frames; ++tick) {
      if (tick)
        draw();
      if (tick > 1 && tick < edge.frames - 1 && tick % 60)
        continue;
      HS_CONTEXT("transition tick", static_cast<int>(tick));
      const auto &state = ComposedFrameWhiteBox::current_frame(effect);
      const auto prepared = Pipeline::prepare_stages(state);
      const auto &layer = std::get<RIVER_STONES_PALETTE + 1>(prepared);
      HS_EXPECT_EQ(std::get<1>(prepared).track_path,
                   Color::modulation_active(layer) &&
                       (layer.source == Pattern::SourceKind::DISPLACEMENT ||
                        (layer.path_mix.active() &&
                         layer.path_mix.path_amount != 0.0f)));
      const auto &palette = std::get<RIVER_STONES_PALETTE>(prepared);
      const auto &lift = std::get<RIVER_STONES_PALETTE + 2>(prepared);
      const auto &mask = std::get<RIVER_STONES_PALETTE + 3>(prepared);
      const Color::ModulationStack<3, HUE, LIFT, OPACITY> stack(
          palette, true, {&layer, &lift, &mask});
      const Color::ModulationState unit_hue{nullptr,
                                            nullptr,
                                            Pattern::SourceKind::DISPLACEMENT,
                                            {M::HUE_ROTATION, 1.0f},
                                            true};
      const Color::ModulationStack<3> reference(palette, true,
                                                {&unit_hue, &lift, &mask});
      const float progress =
          edge.easing(static_cast<float>(tick) / edge.frames);
      for (float path : {0.0f, 0.09f, 0.42f, 0.97f}) {
        const FieldSample field{0.38f, 0.9f, direction, path};
        const float direct = noise * noise_amount;
        const float displaced = path * path_amount;
        const float expected =
            math::wrap_t(from ? hs::lerp(displaced, direct, progress)
                              : hs::lerp(direct, displaced, progress));
        ColorSample carrier{};
        carrier.field = field;
        using Layer = typename Pipeline::NodeAt<RIVER_STONES_PALETTE +
                                                1>::Descriptor::ColorPolicy;
        Layer::apply_endpoint_in_place(carrier, state, layer, false);
        HS_EXPECT_NEAR(carrier.pending_hue, expected, 1e-5f);
        auto ref_field = field;
        ref_field.path_length = expected;
        const auto a = stack.shade(field), b = reference.shade(ref_field);
        HS_EXPECT_EQ(a.color, b.color);
        HS_EXPECT_NEAR(a.alpha, b.alpha, 1e-6f);
      }
      if (tick && tick < edge.frames) {
        PlaneSample plane{{0.15f, 0.17f}, {}, direction, 0.12f};
        const auto warped =
            Pipeline::NodeAt<3>::run(plane, state, std::get<3>(prepared));
        HS_EXPECT_EQ(warped.path_length, plane.path_length);
      }
    }
  }
}

/** @brief Phase-ready and edited Iridescence columns preserve the authored colors. */
inline void test_iridescence_color_tail() {
  check_product_modulation_columns<Iridescence<SMALL_W, SMALL_H>, "modulate",
                                   "modulate2">();
}

/** @brief A bound modulation stack shades one row like unbound evaluation.
 * @tparam Pipeline Render pipeline under test.
 * @tparam Frame Prepared pipeline frame type.
 * @tparam Stack Bound modulation stack type.
 * @param frame Prepared pipeline frame.
 * @param stack Modulation stack bound to the frame. */
template <typename Pipeline, typename Frame, typename Stack>
inline void compare_bound_stack(const Frame &frame, const Stack &stack) {
  for (int x = 0; x < SMALL_W; x += 3) {
    const auto view = math::pixel_to_vector<SMALL_W, SMALL_H>(x, SMALL_H / 3);
    const auto expected = Pipeline::evaluate(view, frame.ctx, frame.prepared);
    const auto actual = Pipeline::shade(view, frame, stack);
    HS_EXPECT_EQ(actual.color, expected.color);
    HS_EXPECT_EQ(actual.alpha, expected.alpha);
  }
}

/** @brief Equal cube endpoints share a phase only at the same interpolation weight. */
inline void test_iridescence_repeated_cube_phase() {
  using namespace Pullback;
  using FX = Iridescence<SMALL_W, SMALL_H>;
  using Pipeline = FX::RenderPipeline;
  reset_globals();
  FX effect;
  effect.init();
  auto from = effect.frame_for_test();
  auto to = from;
  Modulation::Resources<true> old_cube, new_cube;
  const auto config = from.params.template get<"modulate">().modulation;
  bind_modulation_endpoints<"modulate">(from, to, config, old_cube, new_cube,
                                        0.1f, 0.8f);
  for (auto *endpoint : {&from, &to}) {
    auto &layer = endpoint->params.template get<"modulate2">().modulation;
    const auto mechanic = layer.mechanic;
    layer = config;
    layer.mechanic = mechanic;
    endpoint->resources.template get<"modulate2">().modulation =
        endpoint->resources.template get<"modulate">().modulation;
  }
  const FrameInterval interval(from, to);
  auto frame = Pipeline::prepare(interval.at(0.37f));
  const auto &first = std::get<Pipeline::NODE_COUNT - 2>(frame.prepared);
  auto &second = std::get<Pipeline::NODE_COUNT - 1>(frame.prepared);
  HS_EXPECT_TRUE(first.ready && second.ready);
  for (float fraction : {0.37f, 0.82f}) {
    second.cube_fraction = fraction;
    HS_EXPECT_EQ((Color::same_modulation_phase<false, false>(first, second)),
                 fraction == first.cube_fraction);
    const auto stack = Pipeline::bind_modulation_stack(frame);
    compare_bound_stack<Pipeline>(frame, stack);
  }
}

/** @brief Iridescence pipeline sampled at a single instant. */
struct StaticIridescenceSpec : IridescenceSpec {
  static constexpr auto TEMPORAL = Pullback::TemporalPolicy::off();
};

/** @brief Current-only layers bind without a temporal frame. */
inline void test_static_modulation_columns() {
  using namespace Pullback;
  using Pipeline =
      ComposedTraits<SMALL_W, StaticIridescenceSpec>::RenderPipeline;
  static_assert(Pipeline::MODULATION_STACK);
  reset_globals();
  Iridescence<SMALL_W, SMALL_H> effect;
  effect.init();
  const auto frame = Pipeline::prepare(effect.frame_for_test());
  const auto stack = Pipeline::bind_modulation_stack(frame);
  compare_bound_stack<Pipeline>(frame, stack);
}

/** @brief A single-layer bound stack matches the unbound shader across an
 *         interval.
 * @tparam FX Composed effect with one modulation layer.
 * @param from Retained endpoint.
 * @param to Current endpoint. */
template <typename FX>
inline void compare_single_layer_stack(const typename FX::FrameState &from,
                                       const typename FX::FrameState &to) {
  using Pipeline = typename FX::RenderPipeline;
  const Pullback::FrameInterval interval(from, to);
  for (float t : {0.0f, 0.19f, 0.5f, 0.92f, 1.0f}) {
    const auto frame = Pipeline::prepare(interval.at(t));
    const auto stack = Pipeline::bind_modulation_stack(frame);
    const auto scan =
        Pipeline::scan_evaluator([&]() -> const auto & { return stack; });
    for (int x = 0; x < SMALL_W; x += 5) {
      for (int y = 0; y < SMALL_H; y += 3) {
        const auto view = math::pixel_to_vector<SMALL_W, SMALL_H>(x, y);
        const auto expected = Pipeline::shade(view, frame);
        const auto actual = Pipeline::shade(view, frame, scan());
        HS_EXPECT_EQ(actual.color, expected.color);
        HS_EXPECT_EQ(actual.alpha, expected.alpha);
        const auto canonical =
            Pipeline::evaluate(view, frame.ctx, frame.prepared);
        HS_EXPECT_EQ(actual.color, canonical.color);
        HS_EXPECT_EQ(actual.alpha, canonical.alpha);
      }
    }
  }
}

/** @brief Counts pixels a frame's modulation layer changes.
 * @tparam FX Composed effect with one modulation layer.
 * @tparam Key The layer's resource key.
 * @param state Frame with the layer enabled.
 * @return Sampled pixels whose color differs with the layer disabled. */
template <typename FX, Pullback::ResourceKey Key>
inline int modulated_pixels(const typename FX::FrameState &state) {
  using Pipeline = typename FX::RenderPipeline;
  auto bare = state;
  bare.params.template get<Key>().modulation.enabled = false;
  const auto frame = Pipeline::prepare(state);
  const auto unmodulated = Pipeline::prepare(bare);
  int changed = 0;
  for (int x = 0; x < SMALL_W; x += 5)
    for (int y = 0; y < SMALL_H; y += 3) {
      const auto view = math::pixel_to_vector<SMALL_W, SMALL_H>(x, y);
      const auto a = Pipeline::shade(view, frame);
      const auto b = Pipeline::shade(view, unmodulated);
      changed += a.color != b.color || a.alpha != b.alpha;
    }
  return changed;
}

/** @brief A palette followed by one modulation layer binds the shared stack,
 *         which shades as the unbound route does under authored and edited
 *         layers.
 * @tparam FX Composed effect with one modulation layer.
 * @tparam Key The layer's resource key. */
template <typename FX, Pullback::ResourceKey Key>
inline void check_single_layer_stack() {
  using namespace Pullback;
  HS_CONTEXT(FX::EFFECT_ID.data());
  static_assert(FX::RenderPipeline::MODULATION_STACK &&
                FX::RenderPipeline::MODULATION_LAYERS == 1);
  reset_globals();
  FX effect;
  effect.init();
  ComposedHistory<FX> history;
  history.capture(effect.frame_for_test(), persistent_arena);
  run_frames(effect, 1);
  auto from = history.previous;
  auto to = effect.frame_for_test();
  HS_EXPECT_GT((modulated_pixels<FX, Key>(to)), 0);
  compare_single_layer_stack<FX>(from, to);
  BakedPaletteStorage alternate;
  alternate.bake(persistent_arena, Palettes::RICH_SUNSET);
  to.palette = &alternate.view();
  compare_single_layer_stack<FX>(from, to);
  for (auto *state : {&from, &to}) {
    auto &layer = state->params.template get<Key>().modulation;
    layer.mechanic = {ColorModulation::Mechanic::OPACITY, 0.7f};
  }
  HS_EXPECT_GT((modulated_pixels<FX, Key>(to)), 0);
  compare_single_layer_stack<FX>(from, to);
  to.params.template get<Key>().modulation.enabled = false;
  compare_single_layer_stack<FX>(from, to);
}

/** @brief Single-layer noise, sine, displacement and fused-temporal pipelines
 *         bind a stack that shades as their unbound routes. */
inline void test_single_layer_modulation_stack() {
  check_single_layer_stack<AlienBrain<SMALL_W, SMALL_H>, "modulation">();
  check_single_layer_stack<GridWorms<SMALL_W, SMALL_H>, "modulation">();
  check_single_layer_stack<LiquidWindows<SMALL_W, SMALL_H>, "modulate">();
  check_single_layer_stack<KaleidoscopeMelt<SMALL_W, SMALL_H>, "modulation">();
}

/** @brief Static direct noise shares a sample across the two color endpoints. */
inline void test_temporal_direct_noise_endpoint_reuse() {
  using namespace Pullback;
  using FX = AshCloud<SMALL_W, SMALL_H>;
  reset_globals();
  FX effect;
  effect.init();
  auto from = effect.frame_for_test();
  auto to = from;
  auto config = from.params.template get<"modulation">().modulation;
  Modulation::Resources<false> previous, current;
  const auto direction = Pattern::SphereDirection::admit(math::Z_AXIS);
  for (int change = 0; change < 3; ++change) {
    HS_CONTEXT("change", change);
    bind_modulation_endpoints<"modulation">(from, to, config, previous, current,
                                            0.25f, change == 1 ? 0.5f : 0.25f);
    if (change == 2) {
      auto &recipe = to.params.template get<"modulation">().modulation;
      ++recipe.seed;
      current.prepare(recipe, previous.prepared.state);
    }
    const auto column = FrameInterval(from, to).at(0.5f);
    const auto &layer = column.resources.template get<"modulation">();
    HS_EXPECT_EQ(layer.previous_modulation == layer.modulation, change == 0);
    const auto pair = Modulation::sample_pair(*layer.previous_modulation,
                                              *layer.modulation, direction);
    HS_EXPECT_EQ(pair.first, Modulation::sample(previous.prepared, direction));
    HS_EXPECT_EQ(pair.second, Modulation::sample(current.prepared, direction));
  }
  static int samples;
  samples = 0;
  current.prepared.evaluate = [](const Modulation::Prepared &,
                                 const Pattern::SphereDirection &) {
    ++samples;
    return 0.25f;
  };
  const auto pair =
      Modulation::sample_pair(current.prepared, current.prepared, direction);
  HS_EXPECT_EQ(samples, 1);
  HS_EXPECT_EQ(pair.first, pair.second);
}

/** @brief Direct octave-contour noise evaluates its recipe at the column-time
 * clock. */
inline void test_octave_noise_column_phase() {
  using namespace Pullback;
  using FX = AshCloud<SMALL_W, SMALL_H>;
  using Provider =
      ModulationProvider<FX::Binding, "modulation", Pattern::SourceKind::NOISE,
                         Pattern::Evaluation::DIRECT>;
  reset_globals();
  FX effect;
  effect.init();
  auto from = effect.frame_for_test();
  auto to = from;
  auto config = from.params.template get<"modulation">().modulation;
  config.enabled = true;
  config.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, -0.35f};
  config.noise = {2.0f, 0.0002f, Pattern::NoiseBasis::RIDGED3, 3.0f,
                  Pattern::NoiseVariant::OCTAVE_CONTOUR};
  HS_EXPECT_TRUE(Modulation::valid(config));
  Modulation::Resources<false> previous, current;
  constexpr float PHASE_FROM = 0.9999f, PHASE_TO = 0.0001f;
  bind_modulation_endpoints<"modulation">(from, to, config, previous, current,
                                          PHASE_FROM, PHASE_TO);
  for (const float fraction : {0.25f, 0.5f, 0.75f}) {
    const auto column = FrameInterval(from, to).at(fraction);
    HS_EXPECT_TRUE(column.temporal.phase_compatible);
    const auto prepared = Provider::prepare(column);
    HS_EXPECT_TRUE(prepared.ready);
    if (!prepared.ready)
      continue;
    Modulation::Resources<false> reference;
    const auto &exact = prepare_column_reference(reference, config, PHASE_FROM,
                                                 PHASE_TO, fraction);
    for (const auto &direction :
         {math::X_AXIS, math::Y_AXIS, math::Z_AXIS,
          math::Vector(0.3f, 0.4f, 0.5f).normalized()}) {
      PhaseScratch scratch;
      const FieldSample field{0.5f, 0.7f, direction, 0.0f};
      HS_EXPECT_NEAR(
          Color::Modulate<Provider>::sample_phase_scalar(field, prepared,
                                                         scratch),
          Modulation::sample(exact, Pattern::SphereDirection::admit(direction)),
          1e-5f);
    }
  }
}

/** @brief Shades a column twice, once with a layer forced unready, and
 * expects the column-phase fallback to match the bound phase evaluator.
 * @tparam FX Effect with an ordered modulation stack.
 * @tparam Layer Prepared node index of the forced layer.
 * @tparam Frame Composed frame type.
 * @param from Previous frame.
 * @param to Current frame. */
template <typename FX, size_t Layer, typename Frame>
inline void expect_column_phase_matches_ready(const Frame &from,
                                              const Frame &to) {
  using Pipeline = typename FX::RenderPipeline;
  static_assert(Pipeline::MODULATION_STACK);
  const Pullback::FrameInterval interval(from, to);
  for (const float fraction : {0.25f, 0.5f, 0.75f}) {
    auto frame = Pipeline::prepare(interval.at(fraction));
    HS_EXPECT_TRUE(std::get<Layer>(frame.prepared).ready);
    const auto ready = Pipeline::bind_modulation_stack(frame);
    HS_EXPECT_EQ(ready.index(), 1u);
    auto unready_frame = Pipeline::prepare(interval.at(fraction));
    std::get<Layer>(unready_frame.prepared).ready = false;
    const auto unready = Pipeline::bind_modulation_stack(unready_frame);
    HS_EXPECT_EQ(unready.index(), 1u);
    for (int x = 0; x < SMALL_W; x += 3)
      for (const int y : {SMALL_H / 4, SMALL_H / 2}) {
        const auto view = math::pixel_to_vector<SMALL_W, SMALL_H>(x, y);
        const auto expected = Pipeline::shade(view, frame, ready);
        const auto actual = Pipeline::shade(view, unready_frame, unready);
        HS_EXPECT_EQ(actual.color, expected.color);
        HS_EXPECT_NEAR(actual.alpha, expected.alpha, 0.0f);
      }
  }
}

/** @brief Direct noise endpoints with different generators blend both
 * generators sampled at the column-time loop phase. */
inline void test_noise_pair_column_phase() {
  using namespace Pullback;
  Modulation::Config old_config;
  old_config.enabled = true;
  old_config.evaluation = Pattern::Evaluation::DIRECT;
  old_config.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, -0.35f};
  old_config.noise = {1.5f, 0.0002f, Pattern::NoiseBasis::SIMPLEX, 0.0f,
                      Pattern::NoiseVariant::CONFIGURED_SINGLE};
  old_config.seed = 17;
  auto new_config = old_config;
  new_config.noise.scale = 2.25f;
  new_config.seed = 29;
  HS_EXPECT_FALSE(Modulation::phase_compatible(old_config, new_config));
  HS_EXPECT_TRUE(Modulation::noise_pair_compatible(old_config, new_config));
  Modulation::Resources<false> previous, current;
  constexpr float PHASE_FROM = 0.9999f, PHASE_TO = 0.0001f;
  auto clock = Modulation::init(old_config);
  clock.phase.phase_turns = PHASE_FROM;
  previous.prepare(old_config, clock);
  clock.phase.phase_turns = PHASE_TO;
  current.prepare(new_config, clock);
  Color::PhaseModulationState state;
  static_cast<Color::ModulationState &>(state) = {
      &current.prepared, &previous.prepared, Pattern::SourceKind::NOISE,
      new_config.mechanic, true};
  HS_EXPECT_TRUE((Color::column_phase_layer_admitted<true, false>(state)));
  HS_EXPECT_FALSE((Color::column_phase_layer_admitted<false, true>(state)));
  for (const float fraction : {0.25f, 0.5f, 0.75f}) {
    Color::prepare_column_phase<true, false>(state, fraction);
    HS_EXPECT_FALSE(state.ready);
    Modulation::Resources<false> old_reference, new_reference;
    const auto &old_exact = prepare_column_reference(
        old_reference, old_config, PHASE_FROM, PHASE_TO, fraction);
    const auto &new_exact = prepare_column_reference(
        new_reference, new_config, PHASE_FROM, PHASE_TO, fraction);
    for (const auto &direction :
         {math::X_AXIS, math::Y_AXIS, math::Z_AXIS,
          math::Vector(0.3f, 0.4f, 0.5f).normalized()}) {
      const auto admitted = Pattern::SphereDirection::admit(direction);
      PhaseScratch scratch;
      const FieldSample field{0.5f, 0.7f, direction, 0.0f};
      HS_EXPECT_NEAR(
          (Color::sample_column_phase<false>(field, state, fraction, scratch)),
          hs::lerp(Modulation::sample(old_exact, admitted),
                   Modulation::sample(new_exact, admitted), fraction),
          1e-5f);
    }
  }
  auto octave = new_config;
  octave.noise.variant = Pattern::NoiseVariant::OCTAVE_CONTOUR;
  Modulation::Resources<false> octave_current;
  state.current = &octave_current.prepare(octave, clock);
  HS_EXPECT_FALSE((Color::column_phase_layer_admitted<true, false>(state)));
}

/** @brief Involution columns with an unready direct-noise layer, or with
 * reseeded endpoints, bind the column-phase fallback; an unready layer with
 * equal endpoints shades exactly as through its bound phase evaluator. */
inline void test_noise_pair_column_stack() {
  using namespace Pullback;
  using FX = Involution<SMALL_W, SMALL_H>;
  using Pipeline = FX::RenderPipeline;
  reset_globals();
  FX effect;
  effect.init();
  auto from = effect.frame_for_test();
  auto to = from;
  auto config = from.params.template get<"modulate">().modulation;
  config.enabled = true;
  config.source = Pattern::SourceKind::NOISE;
  config.evaluation = Pattern::Evaluation::DIRECT;
  config.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, -0.35f};
  config.noise = {2.0f, 0.0002f, Pattern::NoiseBasis::SIMPLEX, 0.0f,
                  Pattern::NoiseVariant::CONFIGURED_SINGLE};
  Modulation::Resources<false> previous, current;
  bind_modulation_endpoints<"modulate">(from, to, config, previous, current,
                                        0.9999f, 0.0001f);
  expect_column_phase_matches_ready<FX, Pipeline::NODE_COUNT - 1>(from, to);
  auto reseeded = config;
  ++reseeded.seed;
  Modulation::Resources<false> reseeded_current;
  reseeded_current.prepare(reseeded, current.prepared.state);
  to.params.template get<"modulate">().modulation = reseeded;
  to.resources.template get<"modulate">().modulation =
      &reseeded_current.prepared;
  const auto frame = Pipeline::prepare(FrameInterval(from, to).at(0.5f));
  const auto &layer = std::get<Pipeline::NODE_COUNT - 1>(frame.prepared);
  HS_EXPECT_FALSE(layer.ready);
  const auto offset = math::noise_sphere_loop_offset(
      Spacetime::ClockInterval(0.9999f, 0.0001f, 1.0f).sample(0.5f));
  HS_EXPECT_NEAR(layer.noise_offset.x, offset.x, 1e-5f);
  HS_EXPECT_NEAR(layer.noise_offset.y, offset.y, 1e-5f);
  HS_EXPECT_EQ(Pipeline::bind_modulation_stack(frame).index(), 1u);
}

/** @brief Unready axial layers of a dynamic family evaluate their recipe at
 * the column-time clock. */
inline void test_dynamic_axial_column_phase() {
  using namespace Pullback;
  for (const auto source : {Pattern::SourceKind::DIRECTIONAL_SINE,
                            Pattern::SourceKind::SPHERE_INTERFERENCE,
                            Pattern::SourceKind::SPHERE_SMOOTH_GRID}) {
    for (const auto evaluation :
         {Pattern::Evaluation::DIRECT, Pattern::Evaluation::BAKED_CUBE}) {
      HS_CONTEXT("source / evaluation", static_cast<int>(source),
                 static_cast<int>(evaluation));
      const auto config = axial_recipe(source, evaluation);
      HS_EXPECT_TRUE(Modulation::valid(config));
      Modulation::AnalyticAxialResources<> previous, current;
      constexpr float PHASE_FROM = 0.99f, PHASE_TO = 0.01f;
      auto clock = Modulation::init(config);
      clock.phase.phase_turns = PHASE_FROM;
      previous.prepare(config, clock);
      clock.phase.phase_turns = PHASE_TO;
      current.prepare(config, clock);
      HS_EXPECT_FALSE(current.prepared.cube.active);
      Color::PhaseModulationState state;
      static_cast<Color::ModulationState &>(state) = {
          &current.prepared, &previous.prepared, source, config.mechanic, true};
      HS_EXPECT_TRUE((Color::column_phase_layer_admitted<false, true>(state)));
      HS_EXPECT_EQ((Color::column_phase_layer_admitted<true, false>(state)),
                   evaluation == Pattern::Evaluation::DIRECT &&
                       source != Pattern::SourceKind::SPHERE_INTERFERENCE);
      auto direct = config;
      direct.evaluation = Pattern::Evaluation::DIRECT;
      for (const float fraction : {0.25f, 0.5f, 0.75f}) {
        Color::prepare_column_phase<false, true>(state, fraction);
        HS_EXPECT_FALSE(state.ready);
        Modulation::Resources<false> reference;
        const auto &exact = prepare_column_reference(
            reference, direct, PHASE_FROM, PHASE_TO, fraction);
        for (const auto &v : {math::X_AXIS, math::Y_AXIS, math::Z_AXIS,
                              math::Vector(0.3f, 0.4f, 0.5f).normalized(),
                              math::Vector(-0.7f, 0.2f, -0.4f).normalized()}) {
          PhaseScratch scratch;
          const FieldSample field{0.5f, 0.7f, v, 0.0f};
          HS_EXPECT_NEAR(
              (Color::sample_column_phase<true>(field, state, fraction,
                                                scratch)),
              Modulation::sample(exact, Pattern::SphereDirection::admit(v)),
              2e-5f);
        }
      }
      auto changed = config;
      changed.sine.offset += 0.1f;
      changed.interference.offset_b += 0.1f;
      changed.grid.offset_b += 0.1f;
      Modulation::AnalyticAxialResources<> changed_current;
      state.current = &changed_current.prepare(changed, clock);
      HS_EXPECT_FALSE((Color::column_phase_layer_admitted<false, true>(state)));
    }
  }
}

/** @brief An Involution column whose dynamic grid layer is unready shades
 * through the column-phase fallback exactly as through its bound phase
 * evaluator. */
inline void test_dynamic_axial_column_stack() {
  using namespace Pullback;
  using FX = Involution<SMALL_W, SMALL_H>;
  reset_globals();
  FX effect;
  effect.init();
  auto from = effect.frame_for_test();
  auto to = from;
  auto config = from.params.template get<"modulate">().modulation;
  config.enabled = true;
  config.source = Pattern::SourceKind::SPHERE_SMOOTH_GRID;
  config.evaluation = Pattern::Evaluation::DIRECT;
  config.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, 0.35f};
  config.grid.axis = math::Z_AXIS;
  config.grid.axis_b = math::X_AXIS;
  config.grid.frequency = 3.0f;
  config.grid.frequency_b = 2.0f;
  config.grid.offset_b = 0.25f;
  Modulation::Resources<false> previous, current;
  bind_modulation_endpoints<"modulate">(from, to, config, previous, current,
                                        0.99f, 0.01f);
  expect_column_phase_matches_ready<FX, FX::RenderPipeline::NODE_COUNT - 1>(
      from, to);
}

/** @brief AshCloud noise phases cross the loop seam and reject changed recipes. */
inline void test_ash_cloud_noise_column_phase() {
  using namespace Pullback;
  using FX = AshCloud<SMALL_W, SMALL_H>;
  using Provider =
      ModulationProvider<FX::Binding, "modulation", Pattern::SourceKind::NOISE,
                         Pattern::Evaluation::DIRECT>;
  reset_globals();
  FX effect;
  effect.init();
  auto from = effect.frame_for_test();
  auto to = from;
  auto config = from.params.template get<"modulation">().modulation;
  config.enabled = true;
  config.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, -0.35f};
  config.noise.scale = 2.0f;
  config.noise.speed = 0.0002f;
  config.noise.basis = Pattern::NoiseBasis::SIMPLEX;
  config.noise.variant = Pattern::NoiseVariant::CONFIGURED_SINGLE;
  config.noise.contrast = 0.0f;
  Modulation::Resources<false> previous, current;
  bind_modulation_endpoints<"modulation">(from, to, config, previous, current,
                                          0.9999f, 0.0001f);
  HS_EXPECT_TRUE(Modulation::phase_compatible(config, config));
  for (const float fraction : {0.0f, 0.25f, 0.5f, 0.75f, 1.0f}) {
    const auto column = FrameInterval(from, to).at(fraction);
    const auto prepared = Provider::prepare(column);
    HS_EXPECT_EQ(prepared.ready, fraction > 0.0f && fraction < 1.0f);
    if (!prepared.ready)
      continue;
    HS_EXPECT_TRUE(prepared.noise == &std::get<0>(current.prepared.source));
    const float ADVANCE = (0.0001f - 0.9999f) + 1.0f;
    const float phase = math::wrap_t(0.9999f + ADVANCE * fraction);
    const float angle = math::TWO_PI_F * phase;
    const math::Vector offset(math::NOISE_LOOP_RADIUS * cosf(angle),
                              math::NOISE_LOOP_RADIUS * sinf(angle), 0.0f);
    HS_EXPECT_NEAR(prepared.noise_offset.x, offset.x, 1e-5f);
    HS_EXPECT_NEAR(prepared.noise_offset.y, offset.y, 1e-5f);
    HS_EXPECT_EQ(prepared.noise_offset.z, 0.0f);
    for (const auto &direction :
         {math::X_AXIS, math::Y_AXIS, math::Z_AXIS,
          math::Vector(0.3f, 0.4f, 0.5f).normalized()}) {
      const float scalar =
          direct_noise_scalar(std::get<0>(current.prepared.source).noise,
                              direction, config.noise.scale, offset);
      ColorSample sample{Color4(Pixel(2000, 4000, 6000), 0.37f),
                         {0.5f, 0.7f, direction, 2.0f}};
      Color::Modulate<Provider>::apply_phase_in_place(sample, column, prepared);
      HS_EXPECT_NEAR(sample.pending_hue, math::wrap_t(-0.35f * scalar), 1e-6f);
      HS_EXPECT_EQ(sample.color.alpha, 0.37f);
    }
  }
  for (int change = 0; change < 10; ++change) {
    HS_CONTEXT("change", change);
    auto changed = to;
    auto &recipe = changed.params.template get<"modulation">().modulation;
    if (change == 0)
      recipe.noise.scale += 0.1f;
    if (change == 1)
      recipe.noise.speed += 0.0001f;
    if (change == 2)
      ++recipe.seed;
    if (change == 3)
      recipe.noise.basis = Pattern::NoiseBasis::RIDGED3;
    if (change == 4)
      recipe.noise.contrast = 0.1f;
    if (change == 5)
      recipe.noise.variant = Pattern::NoiseVariant::OCTAVE_CONTOUR;
    if (change == 6)
      recipe.enabled = false;
    if (change == 7)
      recipe.mechanic.kind = ColorModulation::Mechanic::OPACITY;
    if (change == 8)
      recipe.source = Pattern::SourceKind::DISPLACEMENT;
    if (change == 9)
      recipe.evaluation = Pattern::Evaluation::BAKED_CUBE;
    HS_EXPECT_FALSE(Modulation::phase_compatible(config, recipe));
    const auto column = FrameInterval(from, changed).at(0.5f);
    HS_EXPECT_FALSE(column.temporal.phase_compatible);
    HS_EXPECT_FALSE(Provider::prepare(column).ready);
  }
  auto octave = config;
  octave.noise.variant = Pattern::NoiseVariant::OCTAVE_CONTOUR;
  HS_EXPECT_TRUE(Modulation::phase_compatible(octave, octave));
  auto baked = config;
  baked.evaluation = Pattern::Evaluation::BAKED_CUBE;
  HS_EXPECT_TRUE(Modulation::phase_compatible(baked, baked));
  auto missing = FrameInterval(from, to).at(0.5f);
  missing.resources.template get<"modulation">().previous_modulation = nullptr;
  HS_EXPECT_FALSE(Provider::prepare(missing).ready);
  missing = FrameInterval(from, to).at(0.5f);
  missing.resources.template get<"modulation">().modulation = nullptr;
  HS_EXPECT_FALSE(Provider::prepare(missing).ready);
}

/** @brief Baked noise cubes share one color tail by blending endpoint taps. */
inline void test_baked_cube_column_phase() {
  using namespace Pullback;
  using FX = GridWarp<SMALL_W, SMALL_H>;
  using Provider =
      ModulationProvider<FX::Binding, "modulate1", Pattern::SourceKind::NOISE,
                         Pattern::Evaluation::BAKED_CUBE>;
  reset_globals();
  FX effect;
  effect.init();
  auto from = effect.frame_for_test();
  auto to = from;
  auto config = from.params.template get<"modulate1">().modulation;
  HS_EXPECT_TRUE(config.evaluation == Pattern::Evaluation::BAKED_CUBE);
  config.enabled = true;
  config.mechanic = {ColorModulation::Mechanic::HUE_ROTATION, 0.4f};
  Modulation::Resources<true> previous, current;
  bind_modulation_endpoints<"modulate1">(from, to, config, previous, current,
                                         0.2f, 0.3f);
  HS_EXPECT_TRUE(previous.prepared.cube.active && current.prepared.cube.active);
  for (const float fraction : {0.25f, 0.5f, 0.75f}) {
    const auto column = FrameInterval(from, to).at(fraction);
    const auto prepared = Provider::prepare(column);
    HS_EXPECT_TRUE(prepared.ready);
    if (!prepared.ready)
      continue;
    for (const auto &direction :
         {math::X_AXIS, math::Y_AXIS, math::Z_AXIS,
          math::Vector(0.3f, -0.4f, 0.5f).normalized()}) {
      const auto direction_value = Pattern::SphereDirection::admit(direction);
      const float scalar =
          hs::lerp(Pattern::bounded_scalar(Pattern::sample_sphere_lut(
                       previous.prepared.cube, direction_value)),
                   Pattern::bounded_scalar(Pattern::sample_sphere_lut(
                       current.prepared.cube, direction_value)),
                   fraction);
      ColorSample sample{Color4(Pixel(2000, 4000, 6000), 0.37f),
                         {0.5f, 0.7f, direction, 2.0f}};
      Color::Modulate<Provider>::apply_phase_in_place(sample, column, prepared);
      HS_EXPECT_NEAR(sample.pending_hue, math::wrap_t(0.4f * scalar), 1e-5f);
    }
  }
  auto unbaked = FrameInterval(from, to).at(0.5f);
  unbaked.resources.template get<"modulate1">().previous_modulation = nullptr;
  HS_EXPECT_FALSE(Provider::prepare(unbaked).ready);

  Modulation::Resources<> visible;
  const auto &lazy =
      Modulation::prepare_visible(visible, config, Modulation::init(config));
  HS_EXPECT_TRUE(lazy.evaluate == Modulation::sample_partial_noise);
  auto partial = FrameInterval(from, to).at(0.5f);
  auto &layer = partial.resources.template get<"modulate1">();
  layer.previous_modulation = &lazy;
  HS_EXPECT_FALSE(Provider::prepare(partial).ready);
  layer.modulation = &lazy;
  const auto prepared = Provider::prepare(partial);
  HS_EXPECT_FALSE(prepared.ready);
  HS_EXPECT_TRUE(prepared.cube_current == nullptr);
  layer.previous_modulation = &previous.prepared;
  HS_EXPECT_FALSE(Provider::prepare(partial).ready);
}

} // namespace hs_test::composed_effect_tests
