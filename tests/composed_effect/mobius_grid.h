/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief MobiusGrid generator, lens phase and segmented render tests. */

#include "tests/composed_effect/context.h"
#include "tests/composed_effect/temporal_sampling.h"
#include <numbers>

namespace hs_test::composed_effect_tests {

/** @brief MobiusGrid probe exposing parameters and the transition driver. */
struct MobiusFrameProbe : MobiusGrid<SMALL_W, SMALL_H> {
  using MobiusGrid<SMALL_W, SMALL_H>::params;
  using MobiusGrid<SMALL_W, SMALL_H>::run_transition;
  using MobiusGrid<SMALL_W, SMALL_H>::transition;
};

/** @brief Mobius departures interpolate generators or hold them during fades. */
inline void test_mobius_automatic_departures_interpolate_generator() {
  for (bool fade : {false, true}) {
    reset_globals();
    MobiusFrameProbe effect;
    effect.init();
    effect.params.template get<"lens">().spin_x = 2.0f;
    const auto from = effect.params;
    const auto target = MobiusFrameProbe::test_preset_params(1);
    effect.transition.from = effect.params;
    effect.transition.to = target;
    effect.transition.frames = 3;
    effect.transition.elapsed_frames = 0;
    effect.transition.swaps_at_midpoint = fade;
    effect.transition.adopted = false;
    effect.transition.active = true;
    effect.run_transition(0.25f);
    if (fade)
      verify_params_equal(effect.params, from);
    else
      HS_EXPECT_NEAR(effect.params.template get<"lens">().spin_x,
                     Pullback::interpolate(from, target, 0.25f)
                         .template get<"lens">()
                         .spin_x,
                     1e-6f);
    for (const float progress : {0.5f, 1.0f})
      effect.run_transition(progress);
    verify_params_equal(effect.params, target);
    HS_EXPECT_FALSE(effect.transition.active);
  }
}

/** @brief Circle motion starts at the last drawn lens pose and retains the source speed. */
inline void test_mobius_circle_clocks() {
  using FX = MobiusGrid<SMALL_W, SMALL_H>;
  using Runtime =
      Pullback::ComposedEffect<SMALL_W, SMALL_H, FX, MobiusGridSpec>;
  using Clocks = Pullback::ComposedClocks<
      Pullback::ComposedTraits<SMALL_W, MobiusGridSpec>, Runtime>;
  auto params = FX::initial_params();
  const auto from = params;
  Clocks live(params), outgoing(from);
  reset_globals();
  StubEffect effect(SMALL_W, SMALL_H);
  Canvas canvas(effect);
  FX::FrameState drawn{};
  auto &last = drawn.resources.get<"lens">();
  last.angle = 0.25f;
  last.magnitude = 0.75f;
  auto &lens = live.get<"lens">();
  Animation::LensPhase phase(lens.angle, lens.magnitude, 1.5f, 4);
  phase.step(canvas);
  HS_EXPECT_NE(lens.angle, last.angle);
  HS_EXPECT_NE(lens.magnitude, last.magnitude);
  outgoing.capture_circle(live, drawn);
  HS_EXPECT_EQ(outgoing.get<"lens">().angle, last.angle);
  HS_EXPECT_EQ(outgoing.get<"lens">().magnitude, last.magnitude);
  params.get<"source">().speed = 0.0f;
  live.advance();
  outgoing.advance_circle(live);
  HS_EXPECT_EQ(outgoing.get<"lens">().angle, live.get<"lens">().angle);
  HS_EXPECT_EQ(outgoing.get<"lens">().magnitude, live.get<"lens">().magnitude);
  HS_EXPECT_EQ(outgoing.get<"source">().primary, from.get<"source">().speed);
}

/** @brief Captured generator sliders replay exactly. */
inline void test_mobius_captured_parameter_restore() {
  reset_globals();
  MobiusFrameProbe effect;
  effect.init();
  effect.params.template get<"lens">().spin_x = 1.25f;
  effect.params.template get<"lens">().push_z = -2.5f;
  const auto expected = effect.params;
  std::vector<std::pair<std::string, float>> captured;
  for (const auto &def : effect.getParameters())
    if (!def.readonly)
      captured.emplace_back(def.name, def.get_requested());
  effect.params = MobiusFrameProbe::test_preset_params(0);
  HS_EXPECT_NE(effect.params.template get<"lens">().spin_x,
               expected.template get<"lens">().spin_x);
  HS_EXPECT_NE(effect.params.template get<"lens">().push_z,
               expected.template get<"lens">().push_z);
  effect.replay_parameter_writes(captured);
  verify_params_equal(effect.params, expected);
}

/** @brief Generator interpolation produces finite, continuous sphere maps. */
inline void test_mobius_generator_interpolation() {
  using Params = Pullback::MobiusGeneratorParams;
  for (int pair = 0; pair < 40; ++pair) {
    Params a, b;
    for (size_t i = 0; i < Params::FIELDS.size(); ++i) {
      a.*Params::FIELDS[i].member = sinf(pair * 1.7f + i) * 2.0f;
      b.*Params::FIELDS[i].member = cosf(pair * 0.9f + i) * 2.0f;
    }
    const auto first =
        Pullback::Lens::prepare_mobius(Pullback::interpolate(a, b, 0.5f));
    const auto second =
        Pullback::Lens::prepare_mobius(Pullback::interpolate(a, b, 0.50001f));
    for (int direction = 0; direction < 40; ++direction) {
      const auto p =
          math::Vector::from_spherical(direction * 0.618f, direction * 0.078f);
      const auto u = math::mobius_transform(p, first);
      const auto v = math::mobius_transform(p, second);
      HS_EXPECT_TRUE(math::finite(u));
      HS_EXPECT_TRUE(math::finite(v));
      HS_EXPECT_LT((u - v).magnitude(), 0.003f);
    }
  }
}

/** @brief MobiusGrid's lens b at a continuous frame time.
 * @param time Frames since init; draw k spans [k, k + 1].
 * @return The circular warp's b at the eased phase of @p time. */
inline math::Complex mobius_grid_b_at(double time) {
  constexpr double PERIOD = MobiusGrid<SMALL_W, SMALL_H>::LENS_PERIOD_FRAMES;
  const double cycle = std::fmod(time, PERIOD) / PERIOD;
  const float angle =
      static_cast<float>(2.0 * std::numbers::pi *
                         math::ease_in_out_sin(static_cast<float>(cycle)));
  return {std::cos(angle), -std::sin(angle)};
}

/** @brief Frame the MobiusGrid schedule selects preset 0 by hand, after its
 *  first automatic Lerp departure has finished. */
inline constexpr int MOBIUS_GRID_MANUAL_PRESET =
    MobiusGrid<SMALL_W, SMALL_H>::PRESET_DWELL_FRAMES +
    Segue::Preset::frames(MobiusGrid<SMALL_W, SMALL_H>::preset_departure(0)) +
    20;

/** @brief Frames the full MobiusGrid schedule draws. */
inline constexpr int MOBIUS_GRID_FRAMES = MOBIUS_GRID_MANUAL_PRESET + 40;

/**
 * @brief Renders MobiusGrid with temporal sampling disabled through its first
 *        Lerp departure, a manual preset and an unpause.
 * @param frames Frames to draw.
 * @param clips Clip schedule to apply, or null for none.
 * @param lens_angles Receives each drawn frame's lens phase angle, or null.
 * @return Every displayed frame.
 */
inline RenderRun
mobius_grid_instantaneous_run(int frames,
                              const ClipSchedule<SMALL_W, SMALL_H> *clips,
                              std::vector<float> *lens_angles = nullptr) {
  using FX = MobiusGrid<SMALL_W, SMALL_H>;
  reset_globals();
  const ScopedTemporalSampling instantaneous(false);
  HS_EXPECT_TRUE(Spacetime::flat_surface());
  FX effect;
  effect.init();
  RenderRun run;
  for (int frame = 0; frame < frames; ++frame) {
    pin_frame_clock(frame);
    if (clips)
      clips->apply(effect, frame);
    if (frame == MOBIUS_GRID_MANUAL_PRESET)
      HS_EXPECT_TRUE(effect.selectPreset(0));
    if (frame == MOBIUS_GRID_MANUAL_PRESET + 20)
      effect.setAnimationsPaused(false);
    run_frames(effect, 1);
    record_frame<SMALL_W, SMALL_H>(run, effect);
    if (lens_angles)
      lens_angles->push_back(
          effect.frame_for_test().resources.template get<"lens">().angle);
  }
  hs::clear_mock_time();
  return run;
}

/** @brief MobiusGrid with temporal sampling disabled renders lit, keeps its
 *  lens on its eased phase through the Lerp departure, the manual preset and
 *  the unpause, and its clipped frames match the unclipped render inside each
 *  clip. */
inline void test_mobius_grid_instantaneous_clips_match_full_render() {
  constexpr ClipSchedule<SMALL_W, SMALL_H> CLIPS{30};
  std::vector<float> lens_angles;
  const RenderRun full =
      mobius_grid_instantaneous_run(MOBIUS_GRID_FRAMES, nullptr, &lens_angles);
  expect_lit("MobiusGrid 96x20", full);
  const RenderRun clipped = mobius_grid_instantaneous_run(
      CLIPS.start + 3 * ClipSchedule<SMALL_W, SMALL_H>::SPAN, &CLIPS);
  expect_clip_matches_full<SMALL_W, SMALL_H>(
      "MobiusGrid 96x20 clips", full, clipped,
      [&](int frame) { return CLIPS.window(frame); });
  for (int draw = 0; draw < MOBIUS_GRID_FRAMES; ++draw) {
    HS_CONTEXT("draw", draw);
    const math::Complex expected = mobius_grid_b_at(draw + 1.0);
    HS_EXPECT_NEAR(cosf(lens_angles[draw]), expected.re, 1e-6f);
    HS_EXPECT_NEAR(-sinf(lens_angles[draw]), expected.im, 1e-6f);
  }
  print_render_hash("MobiusGrid-96x20", "full", full.fold.hash);
  print_render_hash("MobiusGrid-96x20", "clipped", clipped.fold.hash);
}

/** @brief MobiusGrid's lens interpolates between eased frame endpoints
 *  across the phase cycle wrap. */
inline void test_mobius_grid_lens_follows_phase() {
  using FX = MobiusGrid<SMALL_W, SMALL_H>;
  reset_globals();
  FX effect;
  effect.init();
  ComposedHistory<FX> history;
  for (int draw = 0; draw < FX::LENS_PERIOD_FRAMES + 5; ++draw) {
    draw_pinned_frame(effect, draw);
    const auto current = effect.frame_for_test();
    const auto &endpoint = current.resources.template get<"lens">();
    const auto expected_endpoint = mobius_grid_b_at(draw + 1.0);
    HS_EXPECT_NEAR(cosf(endpoint.angle), expected_endpoint.re, 1e-6f);
    HS_EXPECT_NEAR(-sinf(endpoint.angle), expected_endpoint.im, 1e-6f);
    if (history.initialized) {
      const Pullback::FrameInterval sampler(history.previous, current);
      for (float fraction : {0.0f, 0.25f, 0.5f, 0.75f, 1.0f}) {
        const auto sampled = sampler.at(fraction);
        const auto &phase = sampled.resources.template get<"lens">();
        const auto reference =
            sample_frame_reference(history.previous, current, fraction);
        HS_EXPECT_NEAR(phase.angle,
                       reference.resources.template get<"lens">().angle, 1e-6f);
        verify_params_equal(sampled.params, current.params);
      }
    }
    history.capture(current, persistent_arena);
  }
  hs::clear_mock_time();
}

/** @brief Lens provider counting parameter reads during interval preparation. */
struct MobiusIntervalProbeProvider
    : Pullback::LensProvider<Pullback::Binding<
          typename MobiusGrid<SMALL_W, SMALL_H>::FrameState>> {
  /** @brief Parameter reads observed during interval preparation. */
  static inline int parameter_queries = 0;
  /** @brief Returns lens controls while recording the parameter lookup.
   * @param frame Frame context supplying the prepared resources.
   * @return Lens parameter block borrowed from the frame.
   */
  static const Pullback::MobiusGeneratorParams &
  params(const FrameState &frame) {
    ++parameter_queries;
    return frame.params.template get<"lens">();
  }
};

/** @brief Constant Mobius intervals reuse their exponential; varying controls fall back. */
inline void test_mobius_interval_exponential() {
  using FX = MobiusGrid<SMALL_W, SMALL_H>;
  using Policy = Pullback::Lens::MobiusGenerator<MobiusIntervalProbeProvider>;
  reset_globals();
  FX effect;
  effect.init();
  auto from = effect.frame_for_test();
  auto &params = from.params.template get<"lens">();
  params.spin_x = 0.7f;
  params.spin_y = -0.6f;
  params.spin_z = 0.5f;
  params.push_x = 0.6f;
  params.push_y = 0.9f;
  params.push_z = -0.4f;
  from.resources.template get<"lens">().angle = -3.13f;
  from.resources.template get<"lens">().magnitude = 1.7f;
  auto to = from;
  to.resources.template get<"lens">().angle = 3.12f;
  const auto verify = [&](bool cached) {
    const Pullback::FrameInterval interval(from, to);
    const math::MobiusParams *shared = nullptr;
    for (const float fraction : {0.0f, 0.25f, 0.5f, 0.75f, 1.0f}) {
      const auto sampled = interval.at(fraction);
      const auto &phase = sampled.resources.template get<"lens">();
      HS_EXPECT_EQ(phase.mobius_base != nullptr, cached);
      auto temporary_sample = from;
      Pullback::FrameInterval(from, to).at_into(temporary_sample, fraction);
      HS_EXPECT_TRUE(
          temporary_sample.resources.template get<"lens">().mobius_base ==
          nullptr);
      if (cached) {
        if (shared)
          HS_EXPECT_TRUE(shared == phase.mobius_base);
        shared = phase.mobius_base;
      }
      MobiusIntervalProbeProvider::parameter_queries = 0;
      const auto prepared = Policy::prepare(sampled);
      HS_EXPECT_EQ(MobiusIntervalProbeProvider::parameter_queries,
                   cached ? 0 : 1);
      const auto reference = Pullback::Lens::prepare_mobius(
          sampled.params.template get<"lens">(), phase.angle, phase.magnitude);
      for (const auto &point :
           {math::X_AXIS, math::Y_AXIS, math::Z_AXIS, -math::Y_AXIS,
            math::Vector(1, 2, 3).normalized()})
        HS_EXPECT_VEC(math::mobius_transform(point, prepared),
                      math::mobius_transform(point, reference), 2e-6f);
    }
  };
  verify(true);
  to.params.template get<"lens">().spin_x += 0.2f;
  verify(false);
  to.params = from.params;
  to.resources.template get<"lens">().magnitude += 0.1f;
  verify(false);
}

/** @brief Segmented MobiusGrid engines, including clips crossing both arm
 *  boundaries, draw the same pixels as one full-frame engine. */
inline void test_mobius_grid_segmented_matches_single_engine() {
  expect_segments_match_single_engine<MobiusGrid<SMALL_W, SMALL_H>, SMALL_W,
                                      SMALL_H>(24, [](auto &) {});
}

/** @brief The Möbius lens keeps turning while presets are paused. */
inline void test_mobius_grid_circular_animation() {
  using FX = MobiusGrid<SMALL_W, SMALL_H>;
  reset_globals();
  FX effect;
  effect.init();
  const auto authored = effect.serialize_parameters().params;
  run_frames(effect, 1);
  const auto first = effect.frame_for_test().resources.template get<"lens">();
  HS_EXPECT_TRUE(std::isfinite(first.magnitude));
  HS_EXPECT_GT(first.magnitude, 0.0f);
  run_frames(effect, 1);
  const auto second = effect.frame_for_test().resources.template get<"lens">();
  HS_EXPECT_EQ(second.magnitude, first.magnitude);
  HS_EXPECT_NE(first.angle, second.angle);
  verify_params_equal(effect.serialize_parameters().params, authored);
  effect.setAnimationsPaused(true);
  run_frames(effect, 1);
  const auto paused = effect.frame_for_test().resources.template get<"lens">();
  HS_EXPECT_NE(paused.angle, second.angle);
  HS_EXPECT_EQ(paused.magnitude, second.magnitude);
  verify_params_equal(effect.serialize_parameters().params, authored);
  effect.setAnimationsPaused(false);
  run_frames(effect, 1);
  HS_EXPECT_NE(effect.frame_for_test().resources.template get<"lens">().angle,
               paused.angle);
  verify_params_equal(effect.serialize_parameters().params, authored);
}

} // namespace hs_test::composed_effect_tests
