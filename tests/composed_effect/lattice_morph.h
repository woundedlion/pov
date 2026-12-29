/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Planar morphs across source lattices under a tracking, translating
 * affine, and River Stones cell periodicity across the longitude cut.
 */

#include "tests/composed_effect/context.h"

namespace hs_test::composed_effect_tests {

/** @brief Grid and bands behind a path-tracking translating affine and an
 *  optional wave shear between the affine and the sample.
 * @tparam Shear Whether the shear stage is compiled. */
template <bool Shear> struct LatticeMorphSpec : Pullback::Spec {
  static constexpr auto PROJECTION_MOTION = Pullback::ProjectionMotion::STATIC;
  /** @brief Typed stage sequence.
   * @tparam B Pipeline binding. */
  template <typename B>
  using Pipeline = Pullback::Pipeline<
      B, Pullback::Stage::Rotate<Pullback::OuterCameraProvider<B>>,
      Pullback::Stage::Project<typename Pullback::ProjectionPolicyFor<
          Pullback::ProjectionKind::EQUIRECTANGULAR, B>::Type>,
      Pullback::Stage::Warp<typename Pullback::WarpPolicyFor<
          Pullback::AffineParams, B, "affine", true>::Type>,
      std::conditional_t<
          Shear,
          Pullback::Stage::Warp<typename Pullback::WarpPolicyFor<
              Pullback::WaveShearParams, B, "shear", true>::Type>,
          void>,
      Pullback::Stage::Sample<
          Pullback::Source::Planar<B, Pullback::Source::PlanarKind::GRID,
                                   Pullback::Source::PlanarKind::BANDS>>,
      Pullback::Stage::Colorize<
          Pullback::Color::GeneratedPalette<Pullback::ColorProvider<
              B, Pullback::Color::BrightnessEnvelope::NONE>>>,
      Pullback::Stage::Modulate<
          Pullback::Color::Modulate<Pullback::ModulationProvider<
              B, "modulate", Pattern::SourceKind::DISPLACEMENT,
              Pattern::Evaluation::DIRECT>>>>;
};

/** @brief Grid to bands with a timed Lerp between them.
 * @tparam Shear Whether a wave shear separates the affine from the sample. */
template <bool Shear>
struct LatticeMorphProbe
    : Pullback::ComposedEffect<SMALL_W, SMALL_H, LatticeMorphProbe<Shear>,
                               LatticeMorphSpec<Shear>,
                               Control::HookOwnership::INHERITED> {
  /** @brief Composed-effect base. */
  using Base =
      Pullback::ComposedEffect<SMALL_W, SMALL_H, LatticeMorphProbe<Shear>,
                               LatticeMorphSpec<Shear>,
                               Control::HookOwnership::INHERITED>;
  using typename Base::Params;
  /** @brief Version of the serialized parameter schema. */
  static constexpr uint32_t PARAMETER_SCHEMA_VERSION = 1;
  /** @brief Frames spent on each preset before automatic selection. */
  static constexpr uint16_t PRESET_DWELL_FRAMES = 84;
  /** @brief Grid and bands rows sharing every other control. */
  static constexpr auto PRESETS = [] {
    Params params;
    auto &affine = params.template get<"affine">();
    affine.speed = 0.02f;
    affine.translation_x = 3.0f;
    affine.translation_y = 5.0f;
    affine.rotation_rate = 0.3f;
    params.template get<"source_grid">().pattern_freq = 3.0f;
    auto &bands = params.template get<"source_bands">();
    bands.pattern_freq = 4.2f;
    bands.angle = 0.7f;
    params.template get<"modulate">().modulation.mechanic.amount = 0.5f;
    if constexpr (Shear) {
      auto &shear = params.template get<"shear">();
      shear.strength = 0.6f;
      shear.frequency = 1.7f;
      shear.field_angle = 0.4f;
    }
    std::array<PresetEntry<Params>, 2> rows{};
    for (auto &row : rows)
      row = {params, Segue::Preset::Lerp{52, math::ease_in_out_sin}};
    rows[1].params.template get<"source">().source =
        Pullback::Source::PlanarKind::BANDS;
    return rows;
  }();
};

/** @brief A cross-lattice planar morph advances, and each mixed endpoint
 *  converges on its own single-endpoint shading.
 * @tparam FX Lattice morph probe. */
template <typename FX> void check_planar_morph_across_lattices() {
  const auto grid = FX::PRESETS[0].params;
  const auto bands = FX::PRESETS[1].params;
  HS_EXPECT_FALSE(Pullback::same_effective_lattice(
      grid.template get<"source">().lattice(grid), 1.0f,
      bands.template get<"source">().lattice(bands), 1.0f));

  reset_globals();
  pin_frame_clock(0);
  FX effect;
  effect.init();
  for (int frame = 1; frame <= 12; ++frame) {
    draw_pinned_frame(effect, frame);
  }
  const auto live = effect.frame_for_test();
  HS_EXPECT_NE(live.resources.template get<"affine">().phase, 0.0f);

  const auto single = [&](const typename FX::Params &params) {
    auto frame = live;
    frame.params = params;
    frame.resources.template get<"source">().weights =
        params.template get<"source">().weights();
    frame.source_morph = {};
    return frame;
  };
  const auto mixed = [&](const typename FX::Params &from,
                         const typename FX::Params &to, float mix) {
    auto frame = single(mix < 0.5f ? to : from);
    frame.source_morph = {&from, &to, math::ease_linear, mix, mix};
    return frame;
  };
  const auto rounded = [&](const typename FX::Params &from,
                           const typename FX::Params &to) {
    auto frame = single(from);
    frame.source_morph = {&from, &to, math::ease_in_out_sin, 1.0f - 1e-5f,
                          1.0f};
    return frame;
  };
  const auto worst_gap = [](const typename FX::FrameState &a,
                            const typename FX::FrameState &b, int &differing) {
    const typename FX::Frame left(a), right(b);
    uint16_t worst = 0;
    for (int y = -6; y <= 6; ++y)
      for (int x = 0; x < 24; ++x) {
        const float theta = x * (math::TWO_PI_F / 24.0f);
        const float phi = y * 0.22f;
        const math::Vector direction(cosf(phi) * cosf(theta), sinf(phi),
                                     cosf(phi) * sinf(theta));
        const Color4 p = FX::shade(direction, left);
        const Color4 q = FX::shade(direction, right);
        const uint16_t gap = max_channel_gap(p.color, q.color);
        differing += gap > 0;
        worst = std::max(worst, gap);
      }
    return worst;
  };
  constexpr float EPSILON = 1e-5f;
  int endpoints_differ = 0;
  worst_gap(single(grid), single(bands), endpoints_differ);
  HS_EXPECT_GT(endpoints_differ, 0);
  int unused = 0;
  HS_EXPECT_LE(worst_gap(mixed(grid, bands, EPSILON), single(grid), unused),
               uint16_t{64});
  HS_EXPECT_LE(
      worst_gap(mixed(grid, bands, 1.0f - EPSILON), single(bands), unused),
      uint16_t{64});
  HS_EXPECT_LE(worst_gap(rounded(grid, bands), single(bands), unused),
               uint16_t{64});

  using Affine = typename Pullback::WarpPolicyFor<
      Pullback::AffineParams, typename FX::Binding, "affine", true>::Type;
  const auto path = [](const typename FX::FrameState &frame,
                       math::Complex point) {
    return Affine::apply(point, {}, frame, Affine::prepare(frame)).path_length;
  };
  int live_differs = 0;
  for (const math::Complex point :
       {math::Complex{0.4f, -1.1f}, math::Complex{-2.3f, 0.7f},
        math::Complex{2.9f, 1.4f}, math::Complex{-0.6f, -2.8f}}) {
    const float endpoint = path(single(grid), point);
    HS_EXPECT_NEAR(path(mixed(grid, bands, EPSILON), point), endpoint, 1e-3f);
    HS_EXPECT_NEAR(path(mixed(bands, grid, 1.0f - EPSILON), point), endpoint,
                   1e-3f);
    HS_EXPECT_NEAR(path(rounded(bands, grid), point), endpoint, 1e-3f);
    live_differs += fabsf(path(single(bands), point) - endpoint) > 1e-3f;
  }
  HS_EXPECT_GT(live_differs, 0);

  const size_t BANDS = FX::Params::template Family<"source">::index(
      Pullback::Source::PlanarKind::BANDS);
  HS_EXPECT_TRUE(effect.start_document_transition(0, 1));
  const int frames = Segue::Preset::frames(FX::preset_departure(0));
  for (int index = 1; index <= frames; ++index) {
    draw_pinned_frame(effect, 12 + index);
  }
  const auto end = ComposedFrameWhiteBox::current_frame(effect);
  HS_EXPECT_EQ(end.resources.template get<"source">().weights.exact, BANDS);
  HS_EXPECT_FALSE(end.resources.template get<"source">().snapped);
  hs::clear_mock_time();
}

/** @brief An affine adjacent to the sample keeps the declared pipeline and
 *  morphs across lattices. */
inline void test_planar_morph_across_lattices() {
  using FX = LatticeMorphProbe<false>;
  static_assert(
      std::is_same_v<
          typename FX::RenderPipeline,
          LatticeMorphSpec<false>::template Pipeline<typename FX::Binding>>);
  check_planar_morph_across_lattices<FX>();
}

/** @brief A warp between the affine and the sample runs once per endpoint, so
 *  the morph converges on each endpoint rendered alone. */
inline void test_planar_morph_across_lattices_through_warp() {
  using FX = LatticeMorphProbe<true>;
  using Declared =
      LatticeMorphSpec<true>::template Pipeline<typename FX::Binding>;
  static_assert(FX::RenderPipeline::NODE_COUNT + 2 == Declared::NODE_COUNT);
  static_assert(FX::RenderPipeline::STAGE_COUNT == Declared::STAGE_COUNT);
  check_planar_morph_across_lattices<FX>();
}

/** @brief Each River Stones preset's cells meet across the longitude cut. */
inline void test_river_stones_meridian_periodic() {
  using FX = RiverStones<SMALL_W, SMALL_H>;
  using Pipeline = FX::RenderPipeline;
  using Projection = Pipeline::StageAt<2>::ProjectionPolicy;
  using Warp = Pipeline::StageAt<3>::WarpPolicy;
  using Source = Pipeline::StageAt<4>::SourcePolicy;
  reset_globals();
  FX effect;
  effect.init();
  auto state = effect.frame_for_test();
  for (size_t preset = 0; preset < FX::PRESET_IDS.size(); ++preset) {
    state.params = FX::preset(preset).params;
    for (const float phase : {0.0f, 0.125f, 0.31f, 0.5f, 0.875f}) {
      state.resources.template get<"outer_warp">().phase = phase;
      const auto warp = Warp::prepare(state);
      for (int row = -24; row <= 24; ++row) {
        const float latitude = row / 16.0f;
        const auto sample = [&](float side) {
          const math::Vector direction{-cosf(latitude), sinf(latitude),
                                       side * cosf(latitude)};
          const auto plane = Projection::project(direction, state);
          HS_EXPECT_TRUE(side * plane.coords.re > 0.0f);
          const auto step =
              Warp::apply(plane.coords, plane.provenance, state, warp);
          return Source::sample(
              {step.coords, plane.provenance, direction, step.path_length},
              state);
        };
        HS_EXPECT_NEAR(sample(-1e-6f), sample(1e-6f), 1e-4f);
      }
    }
  }
}

/** @brief River Stones morphs translate each lattice independently and snap on preset selection. */
inline void test_river_stones_source_morph() {
  using FX = RiverStones<SMALL_W, SMALL_H>;
  using Pipeline = FX::RenderPipeline;
  using Warp = Pipeline::NodeAt<3>;
  using Source = Pipeline::NodeAt<4>;
  const auto sample = [](const FX::FrameState &frame) {
    const auto prepared = Pipeline::prepare_stages(frame);
    std::array<float, 45> values;
    for (int y = 0; y < 5; ++y) {
      for (int x = 0; x < 9; ++x) {
        Pullback::PlaneSample plane{
            {0.117f + 0.431f * (x - 4), 0.283f + 0.327f * (y - 2)},
            {},
            math::Y_AXIS,
            0.0f};
        plane.provenance.value_weight = 1.0f;
        const auto warped = Warp::run(plane, frame, std::get<3>(prepared));
        values[y * 9 + x] =
            Source::run(warped, frame, std::get<4>(prepared)).value;
      }
    }
    return values;
  };

  reset_globals();
  pin_frame_clock(0);
  FX effect;
  effect.set_clip(0, 1, 0, 1);
  effect.init();
  int clock = 0;
  const auto draw = [&] { draw_pinned_frame(effect, ++clock); };
  for (size_t from : {0u, 1u}) {
    HS_CONTEXT("departing preset", static_cast<int>(from));
    const auto segue =
        std::get<Segue::Preset::Lerp>(FX::preset_departure(from));
    for (int dwell = 0;
         dwell < FX::PRESET_DWELL_FRAMES && effect.getPresetIndex() == from;
         ++dwell)
      draw();
    HS_EXPECT_EQ(effect.getPresetIndex(), 1 - from);
    for (unsigned tick = 1; tick <= segue.frames; ++tick) {
      draw();
      HS_CONTEXT("transition tick", static_cast<int>(tick));
      const auto &frame = ComposedFrameWhiteBox::current_frame(effect);
      const auto actual = sample(frame);
      auto endpoint = frame;
      endpoint.source_morph = {};
      endpoint.params.template get<"source">() =
          FX::preset(from).params.template get<"source">();
      const auto outgoing = sample(endpoint);
      endpoint.params.template get<"source">() =
          FX::preset(1 - from).params.template get<"source">();
      const auto incoming = sample(endpoint);
      const float progress =
          segue.easing(static_cast<float>(tick) / segue.frames);
      if (tick == 1)
        HS_EXPECT_TRUE(outgoing != incoming);
      for (size_t i = 0; i < actual.size(); ++i)
        HS_EXPECT_NEAR(actual[i], hs::lerp(outgoing[i], incoming[i], progress),
                       1e-5f);
    }
  }

  HS_EXPECT_TRUE(effect.start_document_transition(0, 1));
  const auto midpoint = Segue::Preset::frames(FX::preset_departure(0)) / 2;
  for (int tick = 0; tick < midpoint; ++tick)
    draw();
  const auto previous = ComposedFrameWhiteBox::current_frame(effect);
  HS_EXPECT_TRUE(effect.selectPreset(0));
  draw();
  auto current = ComposedFrameWhiteBox::current_frame(effect);
  const auto endpoint = sample(current);
  HS_EXPECT_TRUE(sample(Pullback::FrameInterval(previous, current).at(0.5f)) ==
                 endpoint);
  current.source_morph.snapped = false;
  HS_EXPECT_TRUE(sample(Pullback::FrameInterval(previous, current).at(0.5f)) !=
                 endpoint);
}

} // namespace hs_test::composed_effect_tests
