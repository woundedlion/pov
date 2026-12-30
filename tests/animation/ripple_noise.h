/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Ripple, noise, random-walk and swept-bump animation contracts. */

#include "core/animation/animation.h"
#include "core/animation/transformer.h"
#include "tests/test_fixture.h"
#include "tests/vec_test_util.h"
#include "tests/test_harness.h"
#include "tests/animation/canvas_fixture.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
#include <limits>
#include <type_traits>

namespace hs_test::animation_tests {

// ============================================================================
// Ripple / Noise (the Animation:: classes, distinct from the pure transforms)
// ============================================================================

/**
 * @brief Verifies a Ripple seeds its center, ramps amplitude up then down across
 * its life, pins amplitude to 0 at the duration boundary, and reports done()
 * only on the final frame.
 */
inline void test_ripple_envelope_and_done_boundary() {
  Animation::RippleParams params;
  params.amplitude = 2.0f; // peak captured at construction
  const math::Vector CENTER(0.0f, 1.0f, 0.0f);
  const int DURATION = 20;
  Animation::Ripple ripple(params, CENTER, /*speed=*/0.2f, DURATION);
  Animation::RippleParams half;
  half.amplitude = 1.0f;
  Animation::Ripple half_ripple(half, CENTER, 0.2f, DURATION);

  // Construction zeroes the live amplitude and seats the center.
  HS_EXPECT_NEAR(params.amplitude, 0.0f, 1e-6f);
  HS_EXPECT_NEAR(params.center.y, 1.0f, 1e-6f);

  std::vector<float> amps;
  float prev_phase = params.phase;
  bool phase_advances = true;
  for (int i = 0; i < DURATION; ++i) {
    ripple.step(fake_canvas());
    half_ripple.step(fake_canvas());
    HS_EXPECT_NEAR(half.amplitude, 0.5f * params.amplitude, 1e-6f);
    amps.push_back(params.amplitude);
    if (i < DURATION - 1 && params.phase <= prev_phase)
      phase_advances = false;
    prev_phase = params.phase;
    if (i < DURATION - 1)
      HS_EXPECT_FALSE(ripple.done());
  }
  HS_EXPECT_TRUE(ripple.done()); // t == duration

  HS_EXPECT_TRUE(phase_advances);

  size_t argmax = 0;
  for (size_t i = 0; i < amps.size(); ++i) {
    HS_CONTEXT("frame", static_cast<long long>(i + 1));
    HS_EXPECT_GE(amps[i], 0.0f);
    HS_EXPECT_LE(amps[i], 2.0f);
    if (amps[i] > amps[argmax])
      argmax = i;
  }
  // Unimodal: strictly up to the peak, strictly down after it.
  for (size_t i = 1; i <= argmax; ++i)
    HS_EXPECT_GT(amps[i], amps[i - 1]);
  for (size_t i = argmax + 1; i < amps.size(); ++i)
    HS_EXPECT_LT(amps[i], amps[i - 1]);
  HS_EXPECT_GT(argmax, (size_t)0);
  HS_EXPECT_LT(argmax, amps.size() - 1);
  HS_EXPECT_NEAR(amps.back(), 0.0f, 1e-6f);
  // Phase stops advancing at the boundary, with the envelope.
  HS_EXPECT_NEAR(params.phase, 0.2f * (DURATION - 1), 1e-5f);
}

/** @brief Pausing a ripple and a falling bump holds both sweep endpoints. */
inline void test_paused_transformers_hold_sweep_endpoints() {
  constexpr int DURATION = 40;
  bool paused = false;
  math::Orientation<> orientation;
  Timeline timeline;
  RippleTransformer<1> ripples(timeline);
  BallDropTransformer<1> balls(timeline);
  ripples.init_storage(persistent_arena);
  balls.init_storage(persistent_arena);
  ripples.template_params.amplitude = 1.0f;
  HS_EXPECT_TRUE(ripples.spawn_pausable(&paused, 0, math::Y_AXIS, 0.2f,
                                        DURATION) != nullptr);
  HS_EXPECT_TRUE(balls.spawn_pausable(&paused, 0, orientation, math::Y_AXIS,
                                      0.0f, DURATION) != nullptr);

  timeline.step(fake_canvas());
  timeline.step(fake_canvas());
  const auto wave = ripples.active_params(0);
  const auto bump = balls.active_params(0);
  HS_EXPECT_GT(wave.step_arc(), 0.0f);
  HS_EXPECT_GT(bump.envelope, bump.previous_envelope);
  HS_EXPECT_GT(chord_angle_between(bump.center, bump.previous_center), 0.0);

  paused = true;
  timeline.step(fake_canvas());
  const auto &held_wave = ripples.active_params(0);
  const auto &held_bump = balls.active_params(0);
  HS_EXPECT_EQ(held_wave.step_arc(), 0.0f);
  HS_EXPECT_EQ(held_wave.phase, wave.phase);
  HS_EXPECT_EQ(held_wave.amplitude, wave.amplitude);
  HS_EXPECT_VEC(held_bump.center, bump.center, 0.0f);
  HS_EXPECT_VEC(held_bump.previous_center, bump.center, 0.0f);
  HS_EXPECT_EQ(held_bump.envelope, bump.envelope);
  HS_EXPECT_EQ(held_bump.previous_envelope, bump.envelope);
}

/**
 * @brief Noise publishes its initial linear trajectory and remains perpetual.
 */
inline void test_noise_publishes_time_and_is_perpetual() {
  Animation::NoiseParams params;
  Animation::Noise noise(params); // default duration -1
  HS_EXPECT_FALSE(noise.done());
  HS_EXPECT_NEAR(params.time, 0.0f, 1e-6f);

  for (int i = 1; i <= 5; ++i) {
    noise.step(fake_canvas());
    HS_EXPECT_NEAR(params.time, static_cast<float>(i), 1e-6f);
    HS_EXPECT_FALSE(noise.done());
  }

  params.speed = 0.25f;
  noise.step(fake_canvas());
  HS_EXPECT_NEAR(params.time, 5.25f, 1e-6f);
}

/** @brief Samples a noise loop at a fixed direction.
 * @tparam Params Noise parameter type.
 * @param params Noise parameters and loop coordinate.
 * @return Scalar noise sample. */
template <typename Params> float noise_loop_sample(const Params &params) {
  const math::Vector direction = math::Vector(0.3f, 0.4f, 0.5f).normalized();
  if constexpr (std::is_same_v<Params, Animation::NoiseParams>)
    return noise_transform(direction, params).x;
  else
    return noise_product_field(direction, params);
}

/** @brief Noise samplers follow the loop's linear, turning, and seam coordinates. */
template <typename Params, typename NoiseAnimation>
void test_noise_loop_coordinates_and_samples() {
  struct Fixture {
    float phase;
    float coordinate;
  };
  constexpr Fixture FIXTURES[] = {
      {0.0f, 0.0f},      {960.0f, 960.0f},    {1024.0f, 1000.0f},
      {1088.0f, 960.0f}, {2047.0f, 1.0f},     {2048.0f, 0.0f},
      {2049.0f, -1.0f},  {3072.0f, -1000.0f}, {4095.0f, -1.0f},
      {4096.0f, 0.0f},   {8193.0f, 1.0f}};
  for (const auto &fixture : FIXTURES) {
    for (float sign : {-1.0f, 1.0f}) {
      Params params;
      params.amplitude = 0.5f;
      if constexpr (std::is_same_v<Params, Animation::NoiseParams>)
        params.sync();
      NoiseAnimation animation(params);
      params.speed = sign * fixture.phase;
      animation.step(fake_canvas());
      HS_EXPECT_NEAR(params.time, sign * fixture.coordinate, 1e-5f);
      Params expected;
      expected.amplitude = 0.5f;
      if constexpr (std::is_same_v<Params, Animation::NoiseParams>)
        expected.sync();
      expected.time = sign * fixture.coordinate;
      HS_EXPECT_NEAR(noise_loop_sample(params), noise_loop_sample(expected),
                     1e-6f);
    }
  }

  auto coordinate = [](float phase) {
    Params params;
    NoiseAnimation animation(params);
    params.speed = phase;
    animation.step(fake_canvas());
    return params.time;
  };
  // Inside the turn the coordinate stays between the linear segment's end and
  // the peak, symmetric about the peak and odd in the phase.
  for (float offset : {16.0f, 32.0f, 48.0f}) {
    const float rising = coordinate(1024.0f - offset);
    HS_EXPECT_GT(rising, 960.0f);
    HS_EXPECT_LT(rising, 1000.0f);
    HS_EXPECT_NEAR(coordinate(1024.0f + offset), rising, 1e-5f);
    HS_EXPECT_NEAR(coordinate(-(1024.0f - offset)), -rising, 1e-5f);
    HS_EXPECT_LT(coordinate(1024.0f - offset - 16.0f), rising);
  }
  auto sample = [](float phase) {
    Params params;
    params.amplitude = 0.5f;
    if constexpr (std::is_same_v<Params, Animation::NoiseParams>)
      params.sync();
    NoiseAnimation animation(params);
    params.speed = phase;
    animation.step(fake_canvas());
    return noise_loop_sample(params);
  };
  struct SlopeFixture {
    float phase;
    float slope;
  };
  for (float sign : {-1.0f, 1.0f}) {
    for (const auto &fixture :
         {SlopeFixture{960.0f, 1.0f}, SlopeFixture{1024.0f, 0.0f},
          SlopeFixture{1088.0f, -1.0f}, SlopeFixture{2048.0f, -1.0f}}) {
      const float phase = sign * fixture.phase;
      const float before = coordinate(phase - 1.0f);
      const float current = coordinate(phase);
      const float after = coordinate(phase + 1.0f);
      HS_EXPECT_NEAR((after - before) * 0.5f, fixture.slope, 0.001f);
      if (fixture.phase != 1024.0f)
        HS_EXPECT_NEAR(after - 2.0f * current + before, 0.0f, 0.001f);
      else
        HS_EXPECT_NEAR(after - 2.0f * current + before, sign * (-3.0f / 128.0f),
                       0.0002f);
      constexpr float SAMPLE_STEP = 1.0f / 256.0f;
      const float sample_before = sample(phase - SAMPLE_STEP);
      const float sample_current = sample(phase);
      const float sample_after = sample(phase + SAMPLE_STEP);
      constexpr float SAMPLE_BOUND =
          std::is_same_v<Params, Animation::NoiseParams> ? 0.002f : 0.02f;
      HS_EXPECT_LE(std::fabs(sample_after - sample_before), SAMPLE_BOUND);
      HS_EXPECT_LE(
          std::fabs(sample_after - 2.0f * sample_current + sample_before),
          SAMPLE_BOUND);
    }
  }
}

/** @brief Live speed edits advance the retained noise clock. */
template <typename Params, typename NoiseAnimation>
void test_noise_loop_live_speed() {
  Params params;
  params.time = 7.25f;
  params.speed = 0.25f;
  NoiseAnimation animation(params);
  animation.step(fake_canvas());
  HS_EXPECT_EQ(params.time, 7.5f);
  params.speed = 0.0f;
  animation.step(fake_canvas());
  HS_EXPECT_EQ(params.time, 7.5f);
  params.speed = -0.125f;
  animation.step(fake_canvas());
  HS_EXPECT_EQ(params.time, 7.375f);
}

/** @brief Non-finite speeds hold the last noise publication. */
template <typename Params, typename NoiseAnimation>
void test_noise_loop_nonfinite_speed_holds() {
  Params params;
  params.time = 7.25f;
  params.speed = 0.25f;
  NoiseAnimation animation(params);
  animation.step(fake_canvas());
  for (float speed : {std::numeric_limits<float>::quiet_NaN(),
                      std::numeric_limits<float>::infinity(),
                      -std::numeric_limits<float>::infinity()}) {
    params.speed = speed;
    animation.step(fake_canvas());
    HS_EXPECT_EQ(params.time, 7.5f);
  }
}

/** @brief Publication writes and refreshed parameters preserve the noise clock. */
template <typename Params, typename NoiseAnimation>
void test_noise_loop_published_time_and_refresh() {
  Params params;
  params.time = 7.25f;
  params.speed = 0.25f;
  NoiseAnimation animation(params);
  animation.step(fake_canvas());
  params.speed = -0.125f;
  animation.step(fake_canvas());
  params.time = 123.0f;
  params.speed = 0.0f;
  animation.step(fake_canvas());
  HS_EXPECT_EQ(params.time, 123.0f);
  params.speed = std::numeric_limits<float>::quiet_NaN();
  animation.step(fake_canvas());
  HS_EXPECT_EQ(params.time, 123.0f);
  params.speed = 0.25f;
  animation.step(fake_canvas());
  HS_EXPECT_EQ(params.time, 7.625f);
  Params config;
  config.time = 888.0f;
  config.speed = 0.5f;
  params.refresh_from(config);
  animation.step(fake_canvas());
  HS_EXPECT_EQ(params.time, 8.125f);
  animation.rewind();
  animation.step(fake_canvas());
  HS_EXPECT_EQ(params.time, 8.625f);
}

/** @brief Noise copies and assignments preserve the clock without allocation. */
template <typename Params, typename NoiseAnimation>
void test_noise_loop_copy_and_assignment() {
  Params params;
  params.time = 7.25f;
  params.speed = 0.25f;
  NoiseAnimation animation(params);
  animation.step(fake_canvas());
  const size_t before_copy = persistent_arena.get_offset();
  NoiseAnimation copied(animation);
  animation.step(fake_canvas());
  const float expected_copy = params.time;
  params.time = -1.0f;
  copied.step(fake_canvas());
  HS_EXPECT_EQ(params.time, expected_copy);
  Params old;
  old.time = 23.0f;
  old.speed = 0.5f;
  NoiseAnimation assigned(old);
  assigned = animation;
  animation.step(fake_canvas());
  const float expected_assignment = params.time;
  params.time = -1.0f;
  assigned.step(fake_canvas());
  HS_EXPECT_EQ(params.time, expected_assignment);
  HS_EXPECT_EQ(old.time, 23.0f);
  HS_EXPECT_EQ(persistent_arena.get_offset(), before_copy);
}

/** @brief Non-finite and extreme seeds recover to a finite noise clock. */
template <typename Params, typename NoiseAnimation>
void test_noise_loop_seed_recovery() {
  for (float seed : {std::numeric_limits<float>::quiet_NaN(),
                     std::numeric_limits<float>::infinity(),
                     -std::numeric_limits<float>::infinity()}) {
    Params seeded;
    seeded.time = seed;
    seeded.speed = 0.0f;
    NoiseAnimation seeded_animation(seeded);
    HS_EXPECT_EQ(seeded.time, 0.0f);
    seeded_animation.step(fake_canvas());
    HS_EXPECT_EQ(seeded.time, 0.0f);
    seeded.speed = 0.125f;
    seeded_animation.step(fake_canvas());
    HS_EXPECT_EQ(seeded.time, 0.125f);
  }
  for (float seed : {std::numeric_limits<float>::max(),
                     -std::numeric_limits<float>::max()}) {
    Params seeded;
    seeded.time = seed;
    seeded.speed = 0.0f;
    NoiseAnimation seeded_animation(seeded);
    seeded_animation.step(fake_canvas());
    HS_EXPECT_EQ(seeded.time, seed);
    seeded.speed = 0.125f;
    seeded_animation.step(fake_canvas());
    HS_EXPECT_EQ(seeded.time, 0.125f);
    seeded.speed = seed;
    seeded_animation.step(fake_canvas());
    HS_EXPECT_EQ(seeded.time, 0.125f);
  }
}

/** @brief Default noise clocks continue moving after long continuous uptime. */
template <typename Params, typename NoiseAnimation>
void test_noise_loop_long_uptime() {
  Params params;
  const float speed = params.speed;
  NoiseAnimation animation(params);
  constexpr uint32_t FRAMES = (1u << 24) + 2;
  for (uint32_t frame = 0; frame < FRAMES; ++frame)
    animation.step(fake_canvas());
  double expected = std::fmod(static_cast<double>(FRAMES) * speed, 4096.0);
  if (expected >= 2048.0)
    expected -= 4096.0;
  HS_EXPECT_LE(std::fabs(expected), 960.0);
  HS_EXPECT_NEAR(params.time, static_cast<float>(expected), 1e-4f);
  const float aged = params.time;
  animation.step(fake_canvas());
  HS_EXPECT_NEAR(params.time, static_cast<float>(expected + speed), 1e-4f);
  HS_EXPECT_TRUE(params.time != aged);
}

/** @brief Noise's finite duration still completes on its configured frame. */
inline void test_noise_loop_preserves_finite_duration() {
  Animation::NoiseParams params;
  Animation::Noise animation(params, 2);
  animation.step(fake_canvas());
  HS_EXPECT_FALSE(animation.done());
  HS_EXPECT_EQ(params.time, 1.0f);
  animation.step(fake_canvas());
  HS_EXPECT_TRUE(animation.done());
  HS_EXPECT_EQ(params.time, 2.0f);
}

/** Frames the RandomWalk oracles drive. */
constexpr int RANDOM_WALK_FRAMES = 50;

/**
 * @brief A seeded RandomWalk moves the orientation as a rigid rotation, one
 * bounded step per frame, and follows its seed.
 * @details The orientation is a rotation, so the angle between two probes it
 * carries is invariant and no frame turns a probe farther than the configured
 * speed. The seed pair is the negative control: the same seed replays the
 * trajectory, a different one leaves it.
 */
inline void test_random_walk_stays_unit_and_travels() {
  using Walk = Animation::RandomWalk<288, 4>;
  const Walk::Options options = Walk::Options::Energetic();

  // Records one seeded walk's trace of the probe pair, asserting the rigid-body
  // invariants as it goes.
  auto run = [&](int seed, std::vector<math::Vector> &trace) {
    math::Orientation<4> o; // identity
    FastNoiseLite noise;
    Walk walk(o, math::Y_AXIS, noise, options, seed);
    const math::Vector PROBE = math::X_AXIS, COMPANION = math::Z_AXIS;
    const float rest =
        static_cast<float>(chord_angle_between(PROBE, COMPANION));
    math::Vector prev = o.orient(PROBE);
    float travel = 0.0f;
    for (int fr = 0; fr < RANDOM_WALK_FRAMES; ++fr) {
      HS_CONTEXT("frame", fr);
      walk.step(fake_canvas());
      const math::Vector cur = o.orient(PROBE);
      const math::Vector other = o.orient(COMPANION);
      trace.push_back(cur);
      HS_EXPECT_NEAR(cur.length(), 1.0f, 1e-4f);
      HS_EXPECT_NEAR(other.length(), 1.0f, 1e-4f);
      // Rigid: the probe pair keeps its opening angle.
      HS_EXPECT_NEAR(chord_angle_between(cur, other), rest, 1e-4f);
      const float step = static_cast<float>(chord_angle_between(prev, cur));
      HS_EXPECT_LE(step, options.speed + 1e-4f);
      travel += step;
      prev = cur;
    }
    return travel;
  };

  std::vector<math::Vector> trace, replay, divergent;
  const float travel = run(1234, trace);
  HS_EXPECT_GT(travel, 0.01f);
  HS_EXPECT_LE(travel, options.speed * RANDOM_WALK_FRAMES);

  HS_EXPECT_NEAR(run(1234, replay), travel, 0.0f);
  run(4321, divergent);
  HS_EXPECT_SIZE_OR_RETURN(replay, trace.size());
  HS_EXPECT_SIZE_OR_RETURN(divergent, trace.size());
  double parted = 0.0;
  for (size_t i = 0; i < trace.size(); ++i) {
    HS_CONTEXT("frame", static_cast<long long>(i));
    HS_EXPECT_EQ(replay[i].x, trace[i].x);
    HS_EXPECT_EQ(replay[i].y, trace[i].y);
    HS_EXPECT_EQ(replay[i].z, trace[i].z);
    parted = std::max(parted, chord_angle_between(divergent[i], trace[i]));
  }
  HS_EXPECT_GT(parted, 0.01);
}

/** @brief RandomWalk setters match construction with the same values and ignore NaN. */
inline void test_random_walk_setters_match_construction() {
  using Walk = Animation::RandomWalk<288, 4>;
  constexpr int SEED = 1234;
  const Walk::Options options = Walk::Options::Energetic();
  Walk::Options initial = options;
  initial.speed *= 0.5f;
  initial.noise_scale *= 3.0f;

  math::Orientation<4> built_orientation, set_orientation;
  FastNoiseLite built_noise, set_noise;
  Walk built(built_orientation, math::Y_AXIS, built_noise, options, SEED);
  Walk set(set_orientation, math::Y_AXIS, set_noise, initial, SEED);
  set.set_speed(options.speed);
  set.set_noise_scale(options.noise_scale);
  set.set_speed(std::numeric_limits<float>::quiet_NaN());
  set.set_noise_scale(std::numeric_limits<float>::quiet_NaN());
  for (int frame = 0; frame < RANDOM_WALK_FRAMES; ++frame) {
    HS_CONTEXT("frame", frame);
    built.step(fake_canvas());
    set.step(fake_canvas());
    for (const math::Vector &probe : {math::X_AXIS, math::Z_AXIS})
      HS_EXPECT_VEC(set_orientation.orient(probe),
                    built_orientation.orient(probe), 0.0f);
  }
}

/** @brief Swept bumps match their endpoint profiles. */
inline void test_bump_path_endpoints_match_profile() {
  const math::Vector AXIS(0.0f, 1.0f, 0.0f);
  Animation::BumpParams params;
  params.radius = 0.6f;
  params.amplitude = 0.9f;
  params.previous_center = math::Vector(1.0f, 0.0f, 0.0f);
  params.center = math::Vector(0.0f, 0.0f, 1.0f);
  params.previous_envelope = 0.4f;
  params.envelope = 0.8f;
  Animation::BumpPath path{};
  Animation::BumpCover cover{};
  HS_EXPECT_TRUE(Animation::make_bump_path(params, {}, AXIS, path, cover));
  for (int endpoint = 0; endpoint < 2; ++endpoint) {
    const auto centre = endpoint ? params.center : params.previous_center;
    const float reach =
        params.radius * (endpoint ? params.envelope : params.previous_envelope);
    for (int sample = 1; sample < 10; ++sample) {
      const float d = reach * sample / 10.0f;
      const auto p = centre * cosf(d) + AXIS * sinf(d);
      const float theta = math::fast_acos(p.y);
      const float actual_d =
          math::fast_acos(hs::clamp(math::dot(p, centre), -1.0f, 1.0f));
      const float expected = bump_field_profile(
          params, reach, actual_d,
          hs::clamp(theta - math::PI_F * 0.5f, -actual_d, actual_d));
      HS_EXPECT_NEAR(
          Animation::bump_field_at(p, params, path, theta, float(endpoint)),
          expected, 1e-6f);
    }
  }
}

/** @brief Mid-frame swept bumps match a bump placed at the interpolated centre. */
inline void test_bump_path_interior_matches_interpolated_bump() {
  const math::Vector AXIS = math::Vector(0.3f, 0.8f, -0.5f).normalized();
  const math::Vector START = math::Vector(0.8f, 0.5f, 0.2f).normalized();
  const math::Vector TURN_AXIS = math::Vector(-0.2f, 0.4f, 0.9f).normalized();
  constexpr float TURN = 0.4f;
  Animation::BumpParams params;
  params.axis = AXIS;
  params.radius = 0.6f;
  params.amplitude = 0.9f;
  params.previous_center =
      math::rotate(START, math::make_rotation(TURN_AXIS, -TURN));
  params.center = math::Vector(-0.3f, 0.2f, 0.9f).normalized();
  params.previous_envelope = 0.5f;
  params.envelope = 0.9f;
  Animation::BumpPath path{};
  Animation::BumpCover cover{};
  HS_EXPECT_TRUE(
      Animation::make_bump_path(params, TURN_AXIS * TURN, AXIS, path, cover));
  int displaced = 0;
  for (float t : {0.25f, 0.5f, 0.75f}) {
    HS_CONTEXT("fraction, hundredths", static_cast<int>(100.0f * t));
    Animation::BumpParams placed = params;
    placed.center = (START + (params.center - START) * t).normalized();
    placed.envelope = hs::lerp(params.previous_envelope, params.envelope, t);
    placed.sync();
    const math::Basis cap = math::make_basis(math::Quaternion(), placed.center);
    for (int direction = 0; direction < 8; ++direction)
      for (int sample = 1; sample < 10; ++sample) {
        HS_CONTEXT("sample", direction, sample);
        const float bearing = direction * math::PI_F / 4.0f;
        const float d = placed.field_bound() * sample / 10.0f;
        const math::Vector p =
            cap.v * cosf(d) +
            (cap.u * cosf(bearing) + cap.w * sinf(bearing)) * sinf(d);
        const float expected = bump_field(p, placed);
        const float theta = math::fast_acos(math::dot(AXIS, p));
        HS_EXPECT_NEAR(Animation::bump_field_at(p, params, path, theta, t),
                       expected, 1e-4f);
        displaced += fabsf(expected) > 1e-2f;
      }
  }
  HS_EXPECT_GT(displaced, 0);
}

/** @brief Swept bump covers contain intermediate centres and footprint boundaries. */
inline void test_bump_cover_contains_swept_footprint() {
  for (float y : {0.001135f, 0.0101f}) {
    Animation::BumpParams params;
    params.previous_center = math::X_AXIS;
    params.center = math::Vector(-sqrtf(1.0f - y * y), y, 0);
    params.radius = 0.5f;
    params.previous_envelope = params.envelope = 1.0f;
    Animation::BumpPath path{};
    Animation::BumpCover cover{};
    HS_EXPECT_TRUE(
        Animation::make_bump_path(params, {}, math::Z_AXIS, path, cover));
    for (const auto p : {path.from, path.to}) {
      const double distance = chord_angle_between(cover.centre, p);
      HS_EXPECT_LE(std::min(std::acos(-1.0), distance + params.radius),
                   cover.reach + 1e-6);
    }
  }

  hs::Pcg32 rng(0x82f7a12u);
  const auto direction = [&]() { return rand_cube_vector(rng).normalized(); };
  for (int trial = 0; trial < 300; ++trial) {
    const auto from = direction();
    auto tangent = math::cross(from, direction()).normalized();
    float separation = rand_uniform(rng, 0.0f, math::PI_F);
    if (trial < 8)
      separation = trial == 0 ? 0.0f : math::PI_F - powf(10.0f, -float(trial));
    Animation::BumpParams params;
    params.radius = rand_uniform(rng, 0.05f, 1.55f);
    params.previous_envelope = rand_uniform(rng, 0.0f, 1.0f);
    params.envelope = rand_uniform(rng, 0.0f, 1.0f);
    params.previous_center = from;
    params.center =
        (from * cosf(separation) + tangent * sinf(separation)).normalized();
    Animation::BumpPath path{};
    Animation::BumpCover cover{};
    HS_EXPECT_TRUE(Animation::make_bump_path(
        params, {}, math::Vector(0.0f, 1.0f, 0.0f), path, cover));
    HS_EXPECT_NEAR(path.cos_cover, cosf(fminf(cover.reach, math::PI_F)), 1e-6f);
    for (int step = 0; step <= 128; ++step) {
      const float t = float(step) / 128.0f;
      const auto c_raw = path.from + (path.to - path.from) * t;
      if (math::dot(c_raw, c_raw) < math::EPS_NORMALIZE_SQ)
        continue;
      const auto centre = c_raw.normalized();
      const float reach =
          path.reach_from + (path.reach_to - path.reach_from) * t;
      const auto offset = math::cross(centre, direction()).normalized();
      const auto p = centre * cosf(reach) + offset * sinf(reach);
      const double distance = chord_angle_between(cover.centre, p);
      HS_EXPECT_LE(distance, cover.reach + 1e-5);
      const double centre_distance = chord_angle_between(cover.centre, centre);
      if (cover.reach < math::PI_F)
        HS_EXPECT_LE(centre_distance + reach, cover.reach + 1e-5);
    }
  }
}

/** @brief Bump paths reject at the reach cut without changing either output. */
inline void test_bump_path_reach_cut_and_rejected_outputs() {
  const auto fields = [](const Animation::BumpPath &path,
                         const Animation::BumpCover &cover) {
    return std::array<float, 16>{
        path.from.x,     path.from.y,    path.from.z,    path.to.x,
        path.to.y,       path.to.z,      path.axis_from, path.axis_to,
        path.reach_from, path.reach_to,  path.cos_reach, path.cos_cover,
        cover.centre.x,  cover.centre.y, cover.centre.z, cover.reach};
  };
  const float CUT = Animation::BUMP_REACH_CUT;
  const std::array<float, 4> REACHES{
      0.0f, std::nextafter(CUT, 0.0f), CUT,
      std::nextafter(CUT, std::numeric_limits<float>::infinity())};
  for (float radius : {0.5f, 1.0f, 2.0f}) {
    for (float from : REACHES) {
      for (float to : REACHES) {
        Animation::BumpParams params;
        params.radius = radius;
        params.previous_envelope = from / radius;
        params.envelope = to / radius;
        params.previous_center = math::Vector(1.0f, 0.0f, 0.0f);
        params.center = math::Vector(0.0f, 0.0f, 1.0f);
        Animation::BumpPath path{{1.0f, 2.0f, 3.0f},
                                 {4.0f, 5.0f, 6.0f},
                                 7.0f,
                                 8.0f,
                                 9.0f,
                                 10.0f,
                                 11.0f,
                                 12.0f};
        Animation::BumpCover cover{{13.0f, 14.0f, 15.0f}, 16.0f};
        const auto before = fields(path, cover);
        const bool expected = from > CUT || to > CUT;
        const bool active = Animation::make_bump_path(
            params, {}, math::Vector(0.0f, 1.0f, 0.0f), path, cover);
        HS_EXPECT_EQ(active, expected);
        if (expected) {
          HS_EXPECT_EQ(path.reach_from, from);
          HS_EXPECT_EQ(path.reach_to, to);
        } else {
          const auto after = fields(path, cover);
          for (size_t field = 0; field < before.size(); ++field)
            HS_EXPECT_EQ(after[field], before[field]);
        }
      }
    }
  }
}

} // namespace hs_test::animation_tests
