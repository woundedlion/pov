/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Mobius warp, Mobius flow and lens phase animation.
 */
#pragma once

#include "core/animation/animation.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "tests/animation/canvas_fixture.h"
#include <array>
#include <cstring>
#include <limits>
#include <numbers>

namespace hs_test::animation_tests {

// ============================================================================
// Mobius warps
// ----------------------------------------------------------------------------
// MobiusWarp and MobiusWarpCircular drive b along an eased angle closing at 2π.
// MobiusWarpEvolving modulates all eight coefficients perpetually.
// ============================================================================

/** @brief MobiusWarpEvolving's per-channel modulation frequencies. */
constexpr const auto &MOBIUS_FREQUENCIES =
    Animation::MobiusWarpEvolving::FREQUENCIES;
/// Period of each independently wrapped channel clock.
constexpr double MOBIUS_PERIOD = 2.0 * std::numbers::pi;

/** @brief Reference value of one modulated complex coefficient.
 * @param baseline Original coefficient channels.
 * @param channel Flattened coefficient index.
 * @param angle Current channel angle.
 * @param scale Modulation amplitude.
 * @return Independently modulated channel value. */
inline float mobius_expected_channel(const std::array<float, 8> &baseline,
                                     size_t channel, float angle, float scale) {
  return baseline[channel] + (channel % 2 ? cosf(angle) : sinf(angle)) * scale;
}

/**
 * @brief Flattens Mobius coefficients into channel order.
 * @param p Coefficients to read.
 * @return a.re, a.im, b.re, b.im, c.re, c.im, d.re, d.im.
 */
inline std::array<float, 8> mobius_channels(const math::MobiusParams &p) {
  return {p.a.re, p.a.im, p.b.re, p.b.im, p.c.re, p.c.im, p.d.re, p.d.im};
}

/** @brief MobiusWarp traces an offset circle and closes on its final frame. */
inline void test_mobiuswarp_closes_at_completion() {
  math::MobiusParams params;
  const float SCALE = 0.4f;
  const int DURATION = 8;
  Animation::MobiusWarp warp(params, SCALE, DURATION,
                             {.repeat = false, .easing = math::ease_linear});
  HS_EXPECT_FALSE(warp.done());

  warp.step(fake_canvas()); // t=1: b lifts off the origin
  HS_EXPECT_GT(std::abs(params.b.re) + std::abs(params.b.im), 1e-4f);

  for (int frame = 2; frame < DURATION; ++frame) {
    warp.step(fake_canvas());
    HS_EXPECT_FALSE(warp.done());
    if (frame == 2) {
      HS_EXPECT_NEAR(params.b.re, -SCALE, 1e-4f);
      HS_EXPECT_NEAR(params.b.im, SCALE, 1e-4f);
    } else if (frame == 4) {
      HS_EXPECT_NEAR(params.b.re, -2 * SCALE, 1e-4f);
      HS_EXPECT_NEAR(params.b.im, 0.0f, 1e-4f);
    } else if (frame == 6) {
      HS_EXPECT_NEAR(params.b.re, -SCALE, 1e-4f);
      HS_EXPECT_NEAR(params.b.im, -SCALE, 1e-4f);
    }
  }

  warp.step(fake_canvas()); // t=duration: angle 2π -> b back to 0
  HS_EXPECT_TRUE(warp.done());
  HS_EXPECT_NEAR(params.b.re, 0.0f, 1e-4f);
  HS_EXPECT_NEAR(params.b.im, 0.0f, 1e-4f);
}

/** @brief Verifies a NaN live scale leaves MobiusWarp using its last finite value. */
inline void test_mobiuswarp_retains_last_finite_scale() {
  math::MobiusParams params, reference;
  float live = 0.4f;
  Animation::MobiusWarp warp(params, 0.1f, 8,
                             {.repeat = false, .easing = math::ease_linear});
  Animation::MobiusWarp expected(
      reference, 0.4f, 8, {.repeat = false, .easing = math::ease_linear});
  warp.bind_scale(live);
  warp.step(fake_canvas());
  expected.step(fake_canvas());
  live = std::numeric_limits<float>::quiet_NaN();
  warp.step(fake_canvas());
  expected.step(fake_canvas());
  HS_EXPECT_EQ(params.b.re, reference.b.re);
  HS_EXPECT_EQ(params.b.im, reference.b.im);
}

/**
 * @brief Verifies bind_scale makes step() read the live referent instead of the
 * captured construction-time scale.
 */
inline void test_mobiuswarp_bind_scale_reads_live() {
  math::MobiusParams params;
  float live = 1.0f;
  const int DURATION = 4;
  Animation::MobiusWarp warp(params, /*scale=*/0.0f, DURATION,
                             {.repeat = false, .easing = math::ease_linear});
  warp.bind_scale(live);
  warp.step(
      fake_canvas()); // captured scale is 0, so any motion comes from live
  HS_EXPECT_GT(std::abs(params.b.re) + std::abs(params.b.im), 1e-4f);
}

/**
 * @brief Verifies MobiusWarpCircular traces param b on the |b| == scale circle,
 * landing at (scale, 0) at completion and reporting the done() boundary.
 */
inline void test_mobiuswarp_circular_traces_radius() {
  math::MobiusParams params;
  const float SCALE = 0.3f;
  const int DURATION = 8;
  Animation::MobiusWarpCircular warp(
      params, SCALE, DURATION, {.repeat = false, .easing = math::ease_linear});
  warp.step(fake_canvas()); // |b| sits on the scale-radius circle every frame
  HS_EXPECT_NEAR(
      std::sqrt(params.b.re * params.b.re + params.b.im * params.b.im), SCALE,
      1e-4f);

  for (int i = 1; i < DURATION; ++i) {
    warp.step(fake_canvas());
    if (i == 1) {
      HS_EXPECT_NEAR(params.b.re, 0.0f, 1e-4f);
      HS_EXPECT_NEAR(params.b.im, -SCALE, 1e-4f);
    } else if (i == 3) {
      HS_EXPECT_NEAR(params.b.re, -SCALE, 1e-4f);
      HS_EXPECT_NEAR(params.b.im, 0.0f, 1e-4f);
    } else if (i == 5) {
      HS_EXPECT_NEAR(params.b.re, 0.0f, 1e-4f);
      HS_EXPECT_NEAR(params.b.im, SCALE, 1e-4f);
    }
  }
  HS_EXPECT_TRUE(warp.done());
  // angle 2π: b.re == scale, b.im == 0.
  HS_EXPECT_NEAR(params.b.re, SCALE, 1e-4f);
  HS_EXPECT_NEAR(params.b.im, 0.0f, 1e-4f);
}

/**
 * @brief Verifies MobiusWarpCircular's bind_scale makes step() read the live
 * referent instead of the captured construction-time scale.
 */
inline void test_mobiuswarp_circular_bind_scale_reads_live() {
  math::MobiusParams params;
  float live = 0.5f;
  const int DURATION = 4;
  Animation::MobiusWarpCircular warp(
      params, /*scale=*/0.0f, DURATION,
      {.repeat = false, .easing = math::ease_linear});
  warp.bind_scale(live);
  warp.step(fake_canvas()); // captured scale is 0: any radius comes from live
  HS_EXPECT_NEAR(
      std::sqrt(params.b.re * params.b.re + params.b.im * params.b.im), live,
      1e-4f);
}

/** @brief The circular warp eases both the published angle and b. */
inline void test_mobiuswarp_circular_applies_easing() {
  math::MobiusParams params;
  constexpr float SCALE = 0.4f;
  constexpr int DURATION = 8;
  float angle = 0.0f, magnitude = 0.0f;
  Animation::MobiusWarpCircular warp(
      params, SCALE, DURATION,
      {.repeat = false, .easing = [](float t) { return t * t; }});
  warp.bind_phase(angle, magnitude);
  for (int frame = 1; frame <= DURATION; ++frame) {
    warp.step(fake_canvas());
    const float t = static_cast<float>(frame) / DURATION;
    const float expected = math::TWO_PI_F * t * t;
    HS_EXPECT_NEAR(angle, expected, 1e-6f);
    HS_EXPECT_NEAR(magnitude, SCALE, 1e-6f);
    HS_EXPECT_NEAR(params.b.re, SCALE * cosf(expected), 1e-6f);
    HS_EXPECT_NEAR(params.b.im, -SCALE * sinf(expected), 1e-6f);
  }
}

/** @brief The published phase and live magnitude reproduce the written b. */
inline void test_mobiuswarp_circular_bind_phase_reproduces_b() {
  math::MobiusParams params, reference;
  float live = 0.0f, angle = 0.0f, magnitude = 0.0f;
  Animation::MobiusWarpCircular warp(
      params, /*scale=*/0.1f, /*duration=*/8,
      {.repeat = false, .easing = math::ease_linear});
  warp.bind_scale(live);
  warp.bind_phase(angle, magnitude);
  for (float scale : {0.5f, 0.2f, 0.8f}) {
    live = scale;
    warp.step(fake_canvas());
    Animation::MobiusWarpCircular::write_b(reference, magnitude, angle);
    HS_EXPECT_NEAR(params.b.re, reference.b.re, 1e-6f);
    HS_EXPECT_NEAR(params.b.im, reference.b.im, 1e-6f);
  }
}

/**
 * @brief Verifies MobiusWarpEvolving modulates all eight coefficients within
 * ±scale of their captured baseline, drives each of them, and, being perpetual,
 * never reports done().
 */
inline void test_mobiuswarp_evolving_bounded_and_perpetual() {
  const hs_test::ScopedRng saved_rng;
  hs::random().seed(1337);
  math::MobiusParams params(2.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 3.0f, 0.0f);
  const float SCALE = 0.5f;
  Animation::MobiusWarpEvolving warp(params, SCALE, /*speed=*/0.05f);
  HS_EXPECT_FALSE(warp.done());

  const math::MobiusParams base = params;
  const std::array<float, 8> baseline = mobius_channels(base);
  float peak[8] = {};
  for (int i = 0; i < 50; ++i) {
    warp.step(fake_canvas());
    HS_EXPECT_FALSE(warp.done()); // perpetual: duration -1
    const std::array<float, 8> live = mobius_channels(params);
    for (int c = 0; c < 8; ++c) {
      float delta = std::abs(live[c] - baseline[c]);
      HS_EXPECT_LE(delta, SCALE + 1e-4f);
      peak[c] = std::max(peak[c], delta);
    }
  }
  // 50 frames at speed 0.05 sweeps even the slowest channel past half amplitude.
  for (int c = 0; c < 8; ++c)
    HS_EXPECT_GT(peak[c], 0.5f * SCALE);
}

/** @brief MobiusWarpEvolving::set_scale matches construction with that scale and ignores NaN. */
inline void test_mobiuswarp_evolving_set_scale_matches_construction() {
  const hs_test::ScopedRng saved_rng;
  constexpr float SCALE = 0.5f, SPEED = 0.05f;
  math::MobiusParams built_params, set_params;
  hs::random().seed(1337);
  Animation::MobiusWarpEvolving built(built_params, SCALE, SPEED);
  hs::random().seed(1337);
  Animation::MobiusWarpEvolving set(set_params, 0.1f, SPEED);
  set.set_scale(SCALE);
  set.set_scale(std::numeric_limits<float>::quiet_NaN());
  for (int frame = 0; frame < 8; ++frame) {
    HS_CONTEXT("frame", frame);
    built.step(fake_canvas());
    set.step(fake_canvas());
    const std::array<float, 8> expected = mobius_channels(built_params);
    const std::array<float, 8> observed = mobius_channels(set_params);
    for (int c = 0; c < 8; ++c)
      HS_EXPECT_EQ(observed[c], expected[c]);
  }
}

/** @brief Wrapped channels follow live speeds after large temporal advances. */
inline void test_mobiuswarp_evolving_wrapped_live_channels() {
  HS_EXPECT_EQ(Animation::advance_wrapped(0.0, -1e-20, 0.0, 1.0), 0.0);
  HS_EXPECT_EQ(Animation::advance_wrapped(0.0, 1e-20, 0.0, 1.0), 1e-20);
  const hs_test::ScopedRng saved_rng;
  hs::random().seed(1337);
  math::MobiusParams params;
  const math::MobiusParams base = params;
  const size_t allocated_before = persistent_arena.get_offset();
  Animation::MobiusWarpEvolving warp(params, 0.5f, 0.05f);
  const size_t allocated = persistent_arena.get_offset() - allocated_before;
  HS_EXPECT_GE(allocated, 8 * sizeof(double));
  HS_EXPECT_LE(allocated, 8 * sizeof(double) + alignof(double) - 1);
  const std::array<float, 8> baseline = mobius_channels(base);
  double phases[8] = {};
  float effective_speed = 0.05f;
  for (float speed :
       {0.05f, 0.05f, 1.0f, 1000000000.0f, 0.05f, -0.03f, 0.0f,
        std::numeric_limits<float>::max(), -std::numeric_limits<float>::max(),
        0.05f, std::numeric_limits<float>::quiet_NaN(),
        std::numeric_limits<float>::infinity()}) {
    warp.set_speed(speed);
    if (std::isfinite(speed))
      effective_speed = speed;
    warp.step(fake_canvas());
    const std::array<float, 8> observed = mobius_channels(params);
    for (int i = 0; i < 8; ++i) {
      const double increment = static_cast<double>(effective_speed) *
                               static_cast<double>(MOBIUS_FREQUENCIES[i]);
      phases[i] = std::fmod(phases[i] + std::fmod(increment, MOBIUS_PERIOD),
                            MOBIUS_PERIOD);
      if (phases[i] < 0.0)
        phases[i] += MOBIUS_PERIOD;
      const float angle = static_cast<float>(phases[i]) + warp.phase(i);
      const float expected = mobius_expected_channel(baseline, i, angle, 0.5f);
      HS_EXPECT_TRUE(std::isfinite(observed[i]));
      HS_EXPECT_NEAR(observed[i], expected, 1e-5f);
    }
  }
}

/** @brief Copies and assignments advance independently across rewind. */
inline void test_mobiuswarp_evolving_copy_and_rewind() {
  const hs_test::ScopedRng saved_rng;
  hs::random().seed(1337);
  math::MobiusParams params;
  Animation::MobiusWarpEvolving original(params, 0.5f, 0.05f);
  original.step(fake_canvas());
  const size_t before_copy = persistent_arena.get_offset();
  Animation::MobiusWarpEvolving copied(original);
  HS_EXPECT_GE(persistent_arena.get_offset() - before_copy, 8 * sizeof(double));
  HS_EXPECT_LE(persistent_arena.get_offset() - before_copy,
               8 * sizeof(double) + alignof(double) - 1);
  original.step(fake_canvas());
  const math::MobiusParams expected_copy = params;
  copied.step(fake_canvas());
  HS_EXPECT_TRUE(std::memcmp(&params, &expected_copy, sizeof(params)) == 0);

  math::MobiusParams old;
  const auto untouched = old;
  Animation::MobiusWarpEvolving assigned(old, 0.1f, 0.2f);
  const size_t before_assignment = persistent_arena.get_offset();
  assigned = original;
  HS_EXPECT_EQ(persistent_arena.get_offset(), before_assignment);
  original.step(fake_canvas());
  const math::MobiusParams expected_assignment = params;
  params.a.re = -123.0f;
  assigned.step(fake_canvas());
  HS_EXPECT_EQ(std::memcmp(&old, &untouched, sizeof(old)), 0);
  HS_EXPECT_TRUE(std::memcmp(&params, &expected_assignment, sizeof(params)) ==
                 0);
  const auto *self = &assigned;
  assigned = *self;
  HS_EXPECT_EQ(persistent_arena.get_offset(), before_assignment);
  assigned.rewind();
  original.step(fake_canvas());
  const math::MobiusParams expected_rewind = params;
  assigned.step(fake_canvas());
  HS_EXPECT_TRUE(std::memcmp(&params, &expected_rewind, sizeof(params)) == 0);
}

/** @brief Moves transfer phases and moved-from sources yield zero phases on copy. */
inline void test_mobiuswarp_evolving_move() {
  const hs_test::ScopedRng saved_rng;
  hs::random().seed(1337);
  math::MobiusParams params;
  const math::MobiusParams base = params;
  Animation::MobiusWarpEvolving source(params, 0.5f, 0.05f);
  source.step(fake_canvas());
  Animation::MobiusWarpEvolving oracle(source);
  oracle.step(fake_canvas());
  const auto expected_move = params;
  math::MobiusParams old;
  const auto untouched = old;
  Animation::MobiusWarpEvolving donor(old, 0.5f, 0.05f);
  const size_t before_move = persistent_arena.get_offset();
  Animation::MobiusWarpEvolving moved(std::move(source));
  HS_EXPECT_EQ(persistent_arena.get_offset(), before_move);
  Animation::MobiusWarpEvolving from_moved(source);
  Animation::MobiusWarpEvolving assigned_from_moved(params, 0.1f, 0.2f);
  assigned_from_moved.step(fake_canvas());
  assigned_from_moved = source;
  from_moved.step(fake_canvas());
  {
    const std::array<float, 8> baseline = mobius_channels(base);
    const std::array<float, 8> observed = mobius_channels(params);
    for (int i = 0; i < 8; ++i) {
      const float angle =
          static_cast<float>(static_cast<double>(0.05f) *
                             static_cast<double>(MOBIUS_FREQUENCIES[i])) +
          from_moved.phase(i);
      HS_EXPECT_NEAR(observed[i],
                     mobius_expected_channel(baseline, i, angle, 0.5f), 1e-5f);
    }
  }
  const math::MobiusParams expected_from_moved = params;
  assigned_from_moved.step(fake_canvas());
  HS_EXPECT_TRUE(std::memcmp(&params, &expected_from_moved, sizeof(params)) ==
                 0);
  HS_EXPECT_TRUE(std::isfinite(params.a.re));
  const size_t before_reassign = persistent_arena.get_offset();
  source = donor;
  HS_EXPECT_GE(persistent_arena.get_offset() - before_reassign,
               8 * sizeof(double));
  HS_EXPECT_LE(persistent_arena.get_offset() - before_reassign,
               8 * sizeof(double) + alignof(double) - 1);
  Animation::MobiusWarpEvolving assigned(donor);
  const size_t before_move_assignment = persistent_arena.get_offset();
  assigned = std::move(moved);
  HS_EXPECT_EQ(persistent_arena.get_offset(), before_move_assignment);
  moved = donor;
  HS_EXPECT_GE(persistent_arena.get_offset() - before_move_assignment,
               8 * sizeof(double));
  params.a.re = -123.0f;
  assigned.step(fake_canvas());
  HS_EXPECT_EQ(std::memcmp(&old, &untouched, sizeof(old)), 0);
  HS_EXPECT_TRUE(std::memcmp(&params, &expected_move, sizeof(params)) == 0);
}

/** @brief Completion callbacks copy with a warp and transfer on move. */
inline void test_mobiuswarp_evolving_completion_callbacks() {
  const hs_test::ScopedRng saved_rng;
  hs::random().seed(1337);
  math::MobiusParams params;
  int completions = 0;
  Animation::MobiusWarpEvolving original(params);
  original.then([&]() { ++completions; });
  Animation::MobiusWarpEvolving copied(original);
  Animation::MobiusWarpEvolving moved(std::move(copied));
  Animation::MobiusWarpEvolving assigned(params);
  assigned = std::move(moved);
  original.cancel();
  original.post_callback();
  HS_EXPECT_EQ(completions, 1);
  assigned.cancel();
  assigned.post_callback();
  HS_EXPECT_EQ(completions, 2);
  copied.post_callback();
  moved.post_callback();
  HS_EXPECT_EQ(completions, 2);
}

/** @brief A default-speed step after 2^18 unit-speed frames follows the closed form. */
inline void test_mobiuswarp_evolving_long_uptime() {
  const hs_test::ScopedRng saved_rng;
  hs::random().seed(1337);
  math::MobiusParams params;
  const math::MobiusParams base = params;
  Animation::MobiusWarpEvolving warp(params);
  constexpr uint32_t FRAMES = (1u << 18) + 3;
  warp.set_speed(1.0f);
  for (uint32_t frame = 0; frame < FRAMES; ++frame)
    warp.step(fake_canvas());
  const math::MobiusParams aged = params;
  warp.set_speed(0.01f);
  warp.step(fake_canvas());
  HS_EXPECT_TRUE(std::memcmp(&params, &aged, sizeof(params)) != 0);
  const std::array<float, 8> baseline = mobius_channels(base);
  const std::array<float, 8> observed = mobius_channels(params);
  for (int i = 0; i < 8; ++i) {
    const double accumulated =
        (static_cast<double>(FRAMES) + static_cast<double>(0.01f)) *
        static_cast<double>(MOBIUS_FREQUENCIES[i]);
    const float angle =
        static_cast<float>(std::fmod(accumulated, MOBIUS_PERIOD)) +
        warp.phase(i);
    const float expected = mobius_expected_channel(baseline, i, angle, 0.5f);
    HS_EXPECT_NEAR(observed[i], expected, 1e-5f);
  }
}

/** @brief Verifies invalid ring and line counts keep MobiusFlow finite with a unit product. */
inline void test_mobiusflow_degenerate_inputs_remain_finite() {
  const float NAN_VALUE = std::numeric_limits<float>::quiet_NaN();
  const float INF_VALUE = std::numeric_limits<float>::infinity();
  for (float rings : {-1.0f, NAN_VALUE, INF_VALUE}) {
    for (float lines : {0.0f, NAN_VALUE, INF_VALUE}) {
      math::MobiusParams params;
      Animation::MobiusFlow flow(params, rings, lines, 8, {.repeat = false});
      flow.step(fake_canvas());
      HS_EXPECT_TRUE(std::isfinite(params.a.re));
      HS_EXPECT_TRUE(std::isfinite(params.a.im));
      HS_EXPECT_TRUE(std::isfinite(params.d.re));
      HS_EXPECT_TRUE(std::isfinite(params.d.im));
      HS_EXPECT_NEAR(params.a.re * params.d.re - params.a.im * params.d.im,
                     1.0f, 1e-4f);
      HS_EXPECT_NEAR(params.a.re * params.d.im + params.a.im * params.d.re,
                     0.0f, 1e-4f);
    }
  }
}

/** @brief Verifies a non-finite live ring or line count holds the last finite value. */
inline void test_mobiusflow_nonfinite_live_input_holds_last_value() {
  const float NAN_VALUE = std::numeric_limits<float>::quiet_NaN();
  const float INF_VALUE = std::numeric_limits<float>::infinity();
  math::MobiusParams held_params, ref_params;
  float rings = 3.0f, lines = 5.0f;
  const float REF_RINGS = 3.0f, REF_LINES = 5.0f;
  Animation::MobiusFlow held(held_params, rings, lines, 8, {.repeat = false});
  Animation::MobiusFlow ref(ref_params, REF_RINGS, REF_LINES, 8,
                            {.repeat = false});
  held.step(fake_canvas());
  ref.step(fake_canvas());
  for (float bad : {NAN_VALUE, INF_VALUE}) {
    rings = bad;
    lines = bad;
    held.step(fake_canvas());
    ref.step(fake_canvas());
    HS_EXPECT_EQ(held_params.a.re, ref_params.a.re);
    HS_EXPECT_EQ(held_params.a.im, ref_params.a.im);
    HS_EXPECT_EQ(held_params.d.re, ref_params.d.re);
    HS_EXPECT_EQ(held_params.d.im, ref_params.d.im);
  }
}

/** @brief Mobius flow advances by line angle and ring-scaled log zoom while keeping its coefficients reciprocal. */
inline void test_mobiusflow_step_preserves_unit_product() {
  math::MobiusParams params, denser;
  const float RINGS = 2.0f, DENSER_RINGS = 5.0f, LINES = 4.0f;
  const int DURATION = 8;
  Animation::MobiusFlow flow(params, RINGS, LINES, DURATION, {.repeat = false});
  Animation::MobiusFlow denser_flow(denser, DENSER_RINGS, LINES, DURATION,
                                    {.repeat = false});
  double log_zoom = 0.0;
  for (int i = 0; i < DURATION; ++i) {
    flow.step(fake_canvas());
    denser_flow.step(fake_canvas());
    const double progress = static_cast<double>(i + 1) / DURATION;
    const double magnitude = std::hypot(params.a.re, params.a.im);
    const double log_magnitude = std::log(magnitude);
    const double denser_log_magnitude =
        std::log(std::hypot(denser.a.re, denser.a.im));
    const double angle = progress * 2.0 * std::acos(-1.0) / LINES;
    HS_CONTEXT("flow frame", i);
    if (i == 0)
      log_zoom = log_magnitude / progress;
    HS_EXPECT_GT(log_magnitude, 0.0);
    HS_EXPECT_NEAR(log_magnitude, progress * log_zoom, 1e-5);
    HS_EXPECT_NEAR(denser_log_magnitude * (DENSER_RINGS + 1),
                   log_magnitude * (RINGS + 1), 1e-5);
    HS_EXPECT_NEAR(std::atan2(params.a.im, params.a.re), angle, 1e-5);
    HS_EXPECT_NEAR(std::hypot(params.d.re, params.d.im), 1.0 / magnitude, 1e-5);
    const float re = params.a.re * params.d.re - params.a.im * params.d.im;
    const float im = params.a.re * params.d.im + params.a.im * params.d.re;
    HS_EXPECT_NEAR(re, 1.0f, 1e-4f);
    HS_EXPECT_NEAR(im, 0.0f, 1e-4f);
  }
  HS_EXPECT_GT(std::abs(params.a.im), 1e-3f);
}

/** @brief Lens phase turns once per cycle and retains its last finite scale. */
inline void test_lensphase_retains_last_finite_live_scale() {
  float angle = 0.0f, magnitude = 0.0f, scale = 0.25f;
  Animation::LensPhase phase(angle, magnitude, 0.1f, 4, math::ease_linear);
  phase.bind_scale(scale);
  int step = 0;
  for (float next :
       {0.25f, 0.75f, std::numeric_limits<float>::quiet_NaN(), 0.5f}) {
    scale = next;
    phase.step(fake_canvas());
    HS_EXPECT_EQ(magnitude, std::isfinite(next) ? next : 0.75f);
    HS_EXPECT_NEAR(angle, ++step / 4.0f * math::TWO_PI_F, 1e-5f);
  }
}

} // namespace hs_test::animation_tests
