/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Pullback periodic and burst ripple preparation and sampling tests.
 */

#include "core/render/pullback.h"
#include "core/render/pullback/composed_policies.h"
#include "core/render/pullback/composed_providers.h"
#include "core/render/pullback/sphere_animation.h"
#include "tests/pixel_test_util.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "tests/vec_test_util.h"
#include <algorithm>
#include <cstring>
#include <limits>
#include <utility>

namespace hs_test::pullback_tests {

#if defined(HS_TEST_FAST_MATH)
/** @brief Direction tolerance for reassociated ripple calculations. */
inline constexpr float RIPPLE_DIRECTION_ROUNDOFF =
    4.0f * std::numeric_limits<float>::epsilon();
#else
/** @brief Ripple directions must agree exactly under strict arithmetic. */
inline constexpr float RIPPLE_DIRECTION_ROUNDOFF = 0.0f;
#endif

/** @brief Supplied centers preserve the periodic wave's other prepared fields. */
inline void test_pullback_ripple_supplied_center() {
  Pullback::Surface::PeriodicRippleParams params;
  params.center_azimuth = 0.73f;
  params.center_polar = 1.17f;
  params.strength = 0.15f;
  params.thickness = 0.7f;
  params.decay = 0.2f;
  const auto center =
      math::Vector::from_spherical(params.center_azimuth, params.center_polar);
  const auto other = math::Vector(0.2f, 0.8f, -0.3f).normalized();
  for (float cycle : {-0.25f, 0.0f, 0.01f, 0.5f, 1.0f, 1.25f}) {
    const auto fixed = Pullback::Surface::prepare_ripple(params, cycle);
    const auto supplied =
        Pullback::Surface::prepare_ripple(params, cycle, center);
    HS_EXPECT_EQ(
        std::memcmp(&fixed.ripple, &supplied.ripple, sizeof(fixed.ripple)), 0);
    auto expected = fixed;
    expected.ripple.center = other;
    const auto actual = Pullback::Surface::prepare_ripple(params, cycle, other);
    HS_EXPECT_EQ(
        std::memcmp(&expected.ripple, &actual.ripple, sizeof(expected.ripple)),
        0);
  }
}

/** @brief Ripple phase retains small increments and wave age survives burst wrap. */
inline void test_pullback_ripple_clock_wrap() {
  using namespace Pullback::SphereAnimation;
  BurstRippleParams controls;
  controls.burst_rate = 0.0f;
  RippleState clock;
  advance_ripple(clock, controls);
  HS_EXPECT_EQ(clock.burst_count, 1u);
  clock.phase = 0.5;
  controls.burst_rate = 0x1p-25f;
  advance_ripple(clock, controls);
  HS_EXPECT_EQ(clock.phase, 0.5 + 0x1p-25);
  clock.phase = 1.0 - 0x1p-25;
  advance_ripple(clock, controls);
  HS_EXPECT_EQ(clock.burst_count, 2u);
  HS_EXPECT_EQ(clock.phase, 0.0);
  clock.burst_count = UINT32_MAX;
  clock.phase = 63.0f / 64.0f;
  controls.burst_rate = 1.0f / 64.0f;
  advance_ripple(clock, controls);
  HS_EXPECT_EQ(clock.burst_count, 0u);
  HS_EXPECT_EQ(clock.waves[wave_slot(UINT32_MAX, 0)].burst, UINT32_MAX);
  controls.burst_rate = 0.0f;
  advance_ripple(clock, controls);
  HS_EXPECT_EQ(clock.burst_count, 0u);
  HS_EXPECT_EQ(clock.waves[wave_slot(UINT32_MAX, 0)].age, 1.0f);
}

/** @brief Requires bitwise-equal prepared waves.
 * @param actual Waves under test.
 * @param expected Reference waves. */
inline void
expect_same_waves(const Pullback::SphereAnimation::PreparedRipples &actual,
                  const Pullback::SphereAnimation::PreparedRipples &expected) {
  HS_EXPECT_EQ(actual.count, expected.count);
  for (uint8_t i = 0; i < std::min(actual.count, expected.count); ++i)
    HS_EXPECT_EQ(std::memcmp(&actual.waves[i], &expected.waves[i],
                             sizeof(actual.waves[i])),
                 0);
}

/** @brief Cached and stale burst centers reproduce the uncached waves.
 * @param params Random-center ripple controls.
 * @param state Ripple scheduler state with active waves. */
inline void expect_cached_centers(
    const Pullback::SphereAnimation::BurstRippleParams &params,
    Pullback::SphereAnimation::RippleState state) {
  using namespace Pullback::SphereAnimation;
  BurstCenters cache;
  const auto expect_match = [&] {
    expect_same_waves(prepare_ripples(params, state, false, &cache),
                      prepare_ripples(params, state));
  };
  const auto expect_refresh = [&] {
    expect_match();
    cache.prepare(state);
    HS_EXPECT_TRUE(cache.matches(state));
    expect_match();
  };
  expect_refresh();
  ++state.seed;
  expect_refresh();
  // The new burst reuses the evicted burst's center slot.
  state.waves[wave_slot(state.burst_count, 0)] = {2.0f, state.burst_count};
  ++state.burst_count;
  expect_refresh();
}

/** @brief Sparse and stale burst slots retain canonical prepared waves. */
inline void test_pullback_ripple_burst_centers() {
  using namespace Pullback::SphereAnimation;
  BurstRippleParams params;
  params.period = 91.48529f;
  params.strength = 0.15f;
  params.thickness = 0.7f;
  params.decay = 0.2f;
  RippleState state;
  state.seed = 0x12345678;
  state.burst_count = 4;
  state.waves[4] = {5.0f, 1};
  state.waves[5] = {10.0f, 1};
  state.waves[8] = {params.period, 2};
  state.waves[9] = {params.period - 1.0f, 2};
  state.waves[10] = {params.period + 1.0f, 2};
  state.waves[11] = {4.0f, 2};
  state.waves[12] = {1.0f, 99};
  for (bool random : {false, true}) {
    params.random_center = random;
    const auto actual = prepare_ripples(params, state);
    PreparedRipples reference;
    // Fast-math can narrow division of two promoted floats.
    const volatile double oracle_period = params.period;
    for (uint32_t lag = 4; lag > 0; --lag) {
      const uint32_t burst = state.burst_count - lag;
      for (size_t i = 0; i < 4; ++i) {
        const auto &wave = state.waves[(burst % 4) * 4 + i];
        if (wave.age < 0.0f || wave.age >= params.period || wave.burst != burst)
          continue;
        const float progress =
            static_cast<float>(static_cast<double>(wave.age) / oracle_period);
        auto prepared = Pullback::Surface::prepare_ripple(params, progress);
        if (random)
          prepared.ripple.center = ripple_center(state.seed, burst);
        reference.waves[reference.count++] = prepared;
      }
    }
    HS_EXPECT_EQ(actual.count, uint8_t{4});
    expect_same_waves(actual, reference);
    if (random)
      expect_cached_centers(params, state);
    static RadialTables tables;
    prepare_radial_tables(params, state, tables);
    HS_EXPECT_EQ(tables.count, uint8_t{2});
    for (uint8_t i = 0; i < tables.count; ++i) {
      const auto expected =
          random ? ripple_center(state.seed, i + 1)
                 : Pullback::Surface::prepare_ripple_center(params);
      HS_EXPECT_EQ(tables.groups[i].center, expected);
    }
  }
}

/** @brief Builds one explicitly phased ripple wave.
 * @param center Unit ripple center.
 * @param phase Wave crest distance in radians.
 * @param amplitude Peak displacement in radians.
 * @return Prepared ripple with refreshed rejection bounds. */
inline Pullback::Surface::PreparedRipple
ripple_test_wave(const math::Vector &center, float phase, float amplitude) {
  Animation::RippleWave wave;
  wave.center = center;
  wave.phase = phase;
  wave.amplitude = amplitude;
  wave.decay = 0.0f;
  wave.thickness = 0.7f;
  wave.sync();
  return {wave};
}

/** @brief Builds a ripple support case.
 * @param overlap Include a second burst with an independent center.
 * @return Burst controls and clock state. */
inline auto ripple_support_case(bool overlap) {
  using namespace Pullback::SphereAnimation;
  BurstRippleParams params;
  params.period = 97.46764f;
  params.decay = 0.0f;
  params.center_polar = 0.0f;
  params.random_center = 0;
  RippleState clock;
  clock.burst_count = 2;
  clock.waves[4] = {46.0f, 1};
  clock.waves[5] = {30.0f, 1};
  clock.waves[6] = {14.0f, 1};
  if (overlap) {
    params.random_center = 1;
    clock.waves[0] = {78.0f, 0};
  }
  return std::pair{params, clock};
}

/** @brief Cached group support preserves angular composition at support edges. */
inline void test_pullback_ripple_group_support() {
  using namespace Pullback::SphereAnimation;
  for (bool overlap : {false, true}) {
    const auto [params, clock] = ripple_support_case(overlap);
    const SupportedRipples cached{prepare_ripples(params, clock)};
    const SupportedRipples deferred{prepare_ripples(params, clock, true)};
    HS_EXPECT_EQ(cached.support.count, overlap ? 2 : 1);
    HS_EXPECT_TRUE(cached.support.inverse_width > 0.0);
    const auto &exact = cached.ripples;
    bool saw_travel = false;
    const auto check = [&](const math::Vector &view) {
      const auto tracked = grouped_ripples(view, exact, true);
      saw_travel |= tracked.path_length > 0.0f;
      HS_EXPECT_EQ(supported_ripples(view, deferred, true).path_length,
                   tracked.path_length);
      HS_EXPECT_EQ(supported_ripples(view, cached, true).path_length,
                   tracked.path_length);
      const auto a = grouped_ripples(view, exact, false, &cached.support);
      const auto b = grouped_ripples(view, exact, false);
      const float roundoff =
          tracked.path_length > 0.0f ? RIPPLE_DIRECTION_ROUNDOFF : 0.0f;
      const auto lazy = supported_ripples(view, deferred);
      HS_EXPECT_VEC(lazy.sphere, b.sphere, roundoff);
      const auto ordered = supported_ripples(view, cached);
      HS_EXPECT_VEC(ordered.sphere, b.sphere, roundoff);
      HS_EXPECT_VEC(a.sphere, b.sphere, 0.0f);
      HS_EXPECT_EQ(a.path_length, b.path_length);
    };
    for (int i = 0; i < 256; ++i)
      check(math::fib_spiral(256, 0.5f, i));
    HS_EXPECT_TRUE(saw_travel);
    if (!overlap)
      for (uint8_t i = 0; i < exact.count; ++i) {
        const auto &wave = exact.waves[i].ripple;
        for (float edge : {wave.cos_near, wave.cos_far})
          for (float delta : {-2e-4f, -5e-5f, 0.0f, 5e-5f, 2e-4f}) {
            const float y = hs::clamp(edge + delta, -1.0f, 1.0f);
            check({sqrtf(1.0f - y * y), y, 0.0f});
          }
      }
  }
}

/** @brief Unordered, polar and oversized wave groups fall back to grouped or sequential evaluation. */
inline void test_pullback_ripple_group_support_fallbacks() {
  using namespace Pullback::SphereAnimation;
  const auto [params, clock] = ripple_support_case(true);
  auto merged = prepare_ripples(params, clock);
  merged.waves[2] = merged.waves[1];
  HS_EXPECT_EQ(ripple_group_bands(merged).inverse_width, 0.0);
  merged = prepare_ripples(params, clock);
  merged.waves[1].ripple.decay = 1.0f;
  HS_EXPECT_EQ(ripple_group_bands(merged).inverse_width, 0.0);
  const SupportedRipples edited{merged};
  HS_EXPECT_EQ(supported_ripples(math::Z_AXIS, edited, true).path_length,
               grouped_ripples(math::Z_AXIS, merged, true).path_length);
  const auto a = supported_ripples(math::Z_AXIS, edited);
  const auto b = grouped_ripples(math::Z_AXIS, merged, false);
  HS_EXPECT_VEC(a.sphere, b.sphere, 0.0f);
  PreparedRipples polar;
  polar.count = 1;
  polar.waves[0] = ripple_test_wave(math::Y_AXIS, 0.25f, 0.15f);
  auto &front = polar.waves[0].ripple;
  const SupportedRipples guarded{polar};
  const math::Vector pole_view{0.01f, sqrtf(1.0f - 0.0001f), 0.0f};
  const auto safe = supported_ripples(pole_view, guarded);
  HS_EXPECT_EQ(supported_ripples(pole_view, guarded, true).path_length,
               sequential_ripples(pole_view, polar, true).path_length);
  const auto sequential = sequential_ripples(pole_view, polar, false);
  HS_EXPECT_VEC(safe.sphere, sequential.sphere, 0.0f);
  polar.defer_cosines = true;
  front.cos_near = -1.0f;
  front.cos_far = 1.0f;
  const auto deferred_pole =
      supported_ripples(pole_view, SupportedRipples{polar});
  HS_EXPECT_VEC(deferred_pole.sphere, sequential.sphere, 0.0f);
  PreparedRipples overflow;
  overflow.count = RIPPLE_BURST_GROUPS + 1;
  for (uint8_t i = 0; i < overflow.count; ++i)
    overflow.waves[i] = Pullback::Surface::prepare_ripple(
        params, 0.5f, math::fib_spiral(overflow.count, 0.5f, i));
  const SupportedRipples cached{overflow};
  HS_EXPECT_EQ(cached.support.count, 0);
  for (bool track : {false, true}) {
    const auto a =
        grouped_ripples(math::Y_AXIS, overflow, track, &cached.support);
    const auto b = grouped_ripples(math::Y_AXIS, overflow, track);
    HS_EXPECT_VEC(a.sphere, b.sphere, 0.0f);
    HS_EXPECT_EQ(a.path_length, b.path_length);
  }
}

/** @brief Ripple phase repeats after its configured period. */
inline void test_pullback_periodic_ripple() {
  Pullback::Surface::PeriodicRippleParams clock;
  clock.period = 12.0f;
  HS_EXPECT_EQ(Pullback::Surface::ripple_cycle(0.0f, clock), 0.0f);
  HS_EXPECT_EQ(Pullback::Surface::ripple_cycle(6.0f, clock), 0.5f);
  HS_EXPECT_EQ(Pullback::Surface::ripple_cycle(12.0f, clock), 1.0f);
  Pullback::Surface::PeriodicRippleParams params;
  params.strength = 0.15f;
  params.decay = 0.0f;
  params.thickness = 0.7f;
  params.center_polar = 0.0f;

  const math::Vector midpoint =
      math::Vector::from_spherical(0.0f, 0.5f * math::PI_F);
  const Pullback::SurfaceResult start = Pullback::Surface::periodic_ripple(
      midpoint, Pullback::Surface::prepare_ripple(params, 0.0f), true);
  HS_EXPECT_VEC(start.sphere, midpoint, 0.0f);
  HS_EXPECT_EQ(start.path_length, 0.0f);

  const Pullback::SurfaceResult crest = Pullback::Surface::periodic_ripple(
      midpoint, Pullback::Surface::prepare_ripple(params, 0.5f), true);
  HS_EXPECT_NEAR(crest.sphere.length(), 1.0f, 1e-4f);
  HS_EXPECT_NEAR(crest.path_length, 0.5f * params.strength, 2e-3f);

  const Pullback::SurfaceResult wrapped = Pullback::Surface::periodic_ripple(
      midpoint, Pullback::Surface::prepare_ripple(params, 1.0f), true);
  HS_EXPECT_VEC(wrapped.sphere, start.sphere, 0.0f);
  HS_EXPECT_EQ(wrapped.path_length, start.path_length);

  for (float cycle : {-0.5f, 1.5f}) {
    const auto repeated = Pullback::Surface::periodic_ripple(
        midpoint, Pullback::Surface::prepare_ripple(params, cycle), true);
    HS_EXPECT_VEC(repeated.sphere, crest.sphere, 0.0f);
    HS_EXPECT_EQ(repeated.path_length, crest.path_length);
  }
}

/** @brief Applies the individual ripple kernels in their supplied order.
 * @param view Unit sample direction.
 * @param prepared Active waves.
 * @param support_margin Optional closest distance to a wave support boundary.
 * @param path Optional total angular travel in radians.
 * @return Displaced direction. */
inline math::Vector ripple_test_sequential(
    math::Vector view,
    const Pullback::SphereAnimation::PreparedRipples &prepared,
    float *support_margin = nullptr, float *path = nullptr) {
  if (path)
    *path = 0.0f;
  for (uint8_t i = 0; i < prepared.count; ++i) {
    const auto &wave = prepared.waves[i].ripple;
    if (support_margin && wave.amplitude > RippleKernel::NEGLIGIBLE_AMPLITUDE) {
      const float distance =
          acosf(hs::clamp(math::dot(view, wave.center), -1.0f, 1.0f));
      for (float edge : {wave.phase - 2.0f * wave.half_width(),
                         wave.phase + 2.0f * wave.half_width()})
        if (edge > 0.0f && edge < math::PI_F)
          *support_margin = fminf(*support_margin, fabsf(distance - edge));
    }
    const auto next =
        Pullback::Surface::periodic_ripple(view, prepared.waves[i], false)
            .sphere;
    if (path)
      *path += 2.0f * asinf(0.5f * (next - view).length());
    view = next;
  }
  return view;
}

/** @brief Group rotations preserve the analytic rotation within their domain. */
inline void test_pullback_group_rotation_polynomial() {
  static_assert(RippleKernel::GROUP_ROTATION_POLYNOMIAL_MAX == 0.5f);
  const float outside = std::nextafter(0.5f, 1.0f);
  const float ANGLES[] = {-0.9f,  -outside, -0.5f, -0.49999f, -0.2f,
                          -0.15f, -0.05f,   0.0f,  0.05f,     0.15f,
                          0.2f,   0.49999f, 0.5f,  outside,   0.9f};
  for (int row = 0; row < 13; ++row)
    for (int column = 0; column < 17; ++column) {
      const float y = -0.99f + 1.98f * row / 12;
      const float angle_value = math::TWO_PI_F * column / 17;
      const float radius = sqrtf(1.0f - y * y);
      const math::Vector start(radius * cosf(angle_value), y,
                               radius * sinf(angle_value));
      const math::Vector center =
          math::Vector(cosf(angle_value * 0.37f + 0.2f), 0.3f,
                       sinf(angle_value * 0.71f + 0.4f))
              .normalized();
      const auto cross = math::cross(center, start);
      const float cross_sq = math::dot(cross, cross);
      if (cross_sq < 1e-4f)
        continue;
      const auto axis = cross * (1.0f / sqrtf(cross_sq));
      for (float angle : ANGLES) {
        math::Vector output;
        HS_EXPECT_TRUE(
            RippleKernel::rotate_group(start, center, angle, output));
        const auto reference = RippleKernel::rotate(start, axis, angle);
        const auto delta = output - reference;
        HS_EXPECT_LE(math::dot(delta, delta), 1e-12f);
        HS_EXPECT_NEAR(math::dot(output, output), 1.0f, 1e-6f);
        const double cosine = std::cos(double(angle));
        const double sine = std::sin(double(angle));
        const double dot = double(axis.x) * start.x + double(axis.y) * start.y +
                           double(axis.z) * start.z;
        const double expected[] = {
            start.x * cosine +
                (double(axis.y) * start.z - double(axis.z) * start.y) * sine +
                axis.x * dot * (1.0 - cosine),
            start.y * cosine +
                (double(axis.z) * start.x - double(axis.x) * start.z) * sine +
                axis.y * dot * (1.0 - cosine),
            start.z * cosine +
                (double(axis.x) * start.y - double(axis.y) * start.x) * sine +
                axis.z * dot * (1.0 - cosine)};
        const double error_sq =
            (output.x - expected[0]) * (output.x - expected[0]) +
            (output.y - expected[1]) * (output.y - expected[1]) +
            (output.z - expected[2]) * (output.z - expected[2]);
        HS_EXPECT_LE(error_sq, 1e-12);
        if (fabsf(angle) > 0.5f) {
          HS_EXPECT_VEC(output, reference, RIPPLE_DIRECTION_ROUNDOFF);
        }
      }
    }
}

/** @brief Empty ripple batches preserve the direction and zero travel. */
inline void test_pullback_grouped_ripple_identity() {
  const Pullback::SphereAnimation::PreparedRipples EMPTY{};
  const math::Vector view = math::Vector(0.3f, 0.4f, 0.5f).normalized();
  for (bool track_path : {false, true}) {
    const auto result =
        Pullback::SphereAnimation::grouped_ripples(view, EMPTY, track_path);
    HS_EXPECT_VEC(result.sphere, view, 0.0f);
    HS_EXPECT_EQ(result.path_length, 0.0f);
  }
}

/** @brief A crest rotates outward by its amplitude and reports that arc. */
inline void test_pullback_grouped_ripple_analytic_crest() {
  Pullback::SphereAnimation::PreparedRipples prepared{};
  prepared.count = 1;
  prepared.waves[0] = ripple_test_wave(math::Y_AXIS, math::PI_F * 0.5f, 0.075f);
  const math::Vector expected(cosf(0.075f), -sinf(0.075f), 0.0f);
  const auto tracked =
      Pullback::SphereAnimation::grouped_ripples(math::X_AXIS, prepared, true);
  const auto untracked =
      Pullback::SphereAnimation::grouped_ripples(math::X_AXIS, prepared, false);
  HS_EXPECT_VEC(tracked.sphere, expected, 1e-6f);
  HS_EXPECT_NEAR(tracked.path_length, 0.075f, 1e-6f);
  HS_EXPECT_GT(tracked.path_length, 0.07f);
  HS_EXPECT_VEC(untracked.sphere, tracked.sphere, 0.0f);
  HS_EXPECT_EQ(untracked.path_length, 0.0f);
}

/** @brief Mixed-center batches preserve the launch order of noncommuting waves. */
inline void test_pullback_grouped_ripple_order() {
  Pullback::SphereAnimation::PreparedRipples prepared{};
  prepared.count = 4;
  prepared.waves[0] = ripple_test_wave(math::Y_AXIS, math::PI_F * 0.5f, 0.13f);
  prepared.waves[1] = ripple_test_wave(math::Z_AXIS, math::PI_F * 0.5f, 0.11f);
  prepared.waves[2] = ripple_test_wave(math::Y_AXIS, math::PI_F * 0.5f, 0.09f);
  prepared.waves[3] = ripple_test_wave(math::Y_AXIS, math::PI_F * 0.5f, 0.07f);
  const math::Vector expected = ripple_test_sequential(math::X_AXIS, prepared);
  const auto result =
      Pullback::SphereAnimation::grouped_ripples(math::X_AXIS, prepared, true);
  HS_EXPECT_VEC(result.sphere, expected, 1e-5f);
  std::swap(prepared.waves[0], prepared.waves[3]);
  const math::Vector reversed = ripple_test_sequential(math::X_AXIS, prepared);
  HS_EXPECT_GT((reversed - expected).length(), 1e-4f);
}

/** @brief Preset-range batches remain finite, unit length and geometrically faithful. */
inline void test_pullback_grouped_ripple_parameter_grid() {
  using namespace Pullback::SphereAnimation;
  float max_error = 0.0f, max_interior_error = 0.0f;
  unsigned cutoff_exceptions = 0;
  for (float thickness : {0.7f, 1.4f})
    for (float decay : {0.0f, 5.0f})
      for (float period : {30.0f, 143.0f})
        for (bool random_center : {false, true}) {
          BurstRippleParams params;
          params.strength = 0.15f;
          params.thickness = thickness;
          params.decay = decay;
          params.period = period;
          params.burst_rate = 1.0f / 64.0f;
          params.random_center = random_center;
          RippleState state;
          state.seed = 149502542u;
          for (int frame = 0; frame < 256; ++frame) {
            advance_ripple(state, params);
            const auto prepared = prepare_ripples(params, state);
            for (int i = 0; i < 24; ++i) {
              const math::Vector view = math::fib_spiral(24, 0.5f, i);
              const auto result = grouped_ripples(view, prepared, true);
              const auto untracked = grouped_ripples(view, prepared, false);
              float support_margin = math::PI_F;
              const auto expected =
                  ripple_test_sequential(view, prepared, &support_margin);
              const float error =
                  std::max({fabsf(result.sphere.x - expected.x),
                            fabsf(result.sphere.y - expected.y),
                            fabsf(result.sphere.z - expected.z)});
              max_error = fmaxf(max_error, error);
              if (support_margin > 5e-4f) {
                max_interior_error = fmaxf(max_interior_error, error);
                HS_EXPECT_LE(error, 1e-4f);
              } else
                cutoff_exceptions += error > 1e-4f;
              HS_EXPECT_TRUE(std::isfinite(result.sphere.x));
              HS_EXPECT_TRUE(std::isfinite(result.sphere.y));
              HS_EXPECT_TRUE(std::isfinite(result.sphere.z));
              HS_EXPECT_TRUE(std::isfinite(result.path_length));
              HS_EXPECT_GE(result.path_length, 0.0f);
              HS_EXPECT_NEAR(math::dot(result.sphere, result.sphere), 1.0f,
                             1e-5f);
              HS_EXPECT_LE(error, 0.002f);
              HS_EXPECT_VEC(untracked.sphere, result.sphere, 0.0f);
              HS_EXPECT_EQ(untracked.path_length, 0.0f);
            }
          }
        }
  std::printf("  ripple grid max=%g interior=%g cutoff_exceptions=%u\n",
              max_error, max_interior_error, cutoff_exceptions);
}

/** @brief Ripple guards preserve sequential geometry and angular travel. */
inline void test_pullback_grouped_ripple_guards() {
  using namespace Pullback::SphereAnimation;
  PreparedRipples prepared{};
  prepared.count = 3;
  prepared.waves[0] = ripple_test_wave(math::Z_AXIS, 0.5f * math::PI_F, 0.07f);
  prepared.waves[1] = ripple_test_wave(math::Y_AXIS, 0.32310888f, 0.15f);
  prepared.waves[2] = ripple_test_wave(math::Y_AXIS, 0.5f * math::PI_F, 0.2f);
  for (const math::Vector &view :
       {math::Y_AXIS, -math::Y_AXIS, math::X_AXIS, 1.0001f * math::X_AXIS,
        math::Vector(sinf(0.02f), cosf(0.02f), 0.0f)}) {
    float path;
    const auto expected =
        ripple_test_sequential(view, prepared, nullptr, &path);
    const auto result = grouped_ripples(view, prepared, true);
    HS_EXPECT_VEC(result.sphere, expected, 1e-5f);
    HS_EXPECT_NEAR(result.path_length, path, 1e-4f);
  }
}

/** @brief Tiny-wave travel stays continuous across the radial-basis fallback. */
inline void test_pullback_grouped_ripple_path_continuity() {
  using namespace Pullback::SphereAnimation;
  PreparedRipples prepared{};
  prepared.count = 1;
  const float distance = asinf(0.01f);
  prepared.waves[0] =
      ripple_test_wave(math::Y_AXIS, distance + 0.99f * 0.175f, 0.002f);
  const float below = distance - 1e-6f;
  const float above = distance + 1e-6f;
  const auto a = grouped_ripples(math::Vector(sinf(below), cosf(below), 0.0f),
                                 prepared, true);
  const auto b = grouped_ripples(math::Vector(sinf(above), cosf(above), 0.0f),
                                 prepared, true);
  HS_EXPECT_GT(a.path_length, 1e-5f);
  HS_EXPECT_GT(b.path_length, 1e-5f);
  HS_EXPECT_NEAR(a.path_length, b.path_length, 2e-6f);
  HS_EXPECT_LT((a.sphere - b.sphere).length(), 1e-5f);
}

/** @brief Baked validity preserves every endpoint-cell admission and transfer bit. */
inline void test_pullback_radial_cell_validity() {
  using namespace Pullback::SphereAnimation;
  static RadialTables tables;
  tables = {};
  HS_EXPECT_FALSE(tables.validity_ready);
  tables.enabled = true;
  tables.count = 1;
  auto &group = tables.groups[0];
  group.previous.fill({.04f, .1f});
  group.current.fill({.08f, .2f});
  const auto check = [&]() {
    prepare_radial_validity(tables);
    HS_EXPECT_TRUE(tables.validity_ready);
    for (size_t cell = 0; cell < RadialGroup::SAMPLES - 1; ++cell) {
      const bool valid = !(group.previous[cell].path < 0.0f ||
                           group.previous[cell + 1].path < 0.0f ||
                           group.current[cell].path < 0.0f ||
                           group.current[cell + 1].path < 0.0f);
      HS_EXPECT_EQ(bool(tables.valid_cells[0][cell]), valid);
      const float distance =
          (float(cell) + .375f) * (math::PI_F / (RadialGroup::SAMPLES - 1));
      for (bool track_path : {false, true}) {
        RadialTransfer expected{.123f, .456f}, actual = expected;
        const bool expected_value = RippleKernel::sample_transfer(
            group.previous, group.current, distance, .625f, track_path,
            expected);
        const bool actual_value = RippleKernel::sample_transfer(
            group.previous, group.current, distance, .625f, track_path, actual,
            tables.valid_cells[0].data());
        HS_EXPECT_EQ(actual_value, expected_value);
        HS_EXPECT_EQ(std::memcmp(&actual, &expected, sizeof(actual)), 0);
      }
    }
  };
  check();
  for (int endpoint : {0, 1})
    for (size_t node :
         {size_t{0}, size_t{1}, size_t{RadialGroup::SAMPLES - 1} / 2,
          size_t{RadialGroup::SAMPLES - 1}}) {
      auto &curve = endpoint == 0 ? group.previous : group.current;
      const float saved = curve[node].path;
      curve[node].path = -1.0f;
      check();
      curve[node].path = saved;
    }
  group.previous[0].path = -0.0f;
  group.current[0].path = std::numeric_limits<float>::quiet_NaN();
  check();
  RadialTransfer expected{.123f, .456f}, actual = expected;
  const bool expected_value = RippleKernel::sample_transfer(
      group.previous, group.current, math::PI_F, .25f, true, expected);
  const bool actual_value = RippleKernel::sample_transfer(
      group.previous, group.current, math::PI_F, .25f, true, actual,
      tables.valid_cells[0].data());
  HS_EXPECT_EQ(actual_value, expected_value);
  HS_EXPECT_EQ(std::memcmp(&actual, &expected, sizeof(actual)), 0);
}

/** @brief Owned masks match unmasked radial output through supported and rejected updates. */
inline void test_pullback_radial_validity_lifetime() {
  using namespace Pullback::SphereAnimation;
  static RadialTables tables;
  tables = {};
  BurstRippleParams params;
  params.period = 80.0f;
  params.burst_rate = 1.0f / 64.0f;
  RippleState state;
  state.seed = 149502542u;
  uint64_t successes = 0;
  for (int frame = 0; frame < 600; ++frame) {
    if (frame == 173)
      params.strength = .12f;
    if (frame == 279)
      params.period = 143.0f;
    if (frame == 381)
      params.random_center = 0;
    if (frame == 419) {
      auto unsupported = params;
      unsupported.thickness = .1f;
      prepare_radial_tables(unsupported, state, tables, true);
      HS_EXPECT_FALSE(tables.enabled);
      HS_EXPECT_FALSE(tables.validity_ready);
    }
    advance_ripple(state, params);
    prepare_radial_tables(params, state, tables, true);
    HS_EXPECT_TRUE(tables.enabled);
    HS_EXPECT_TRUE(tables.validity_ready);
    for (int probe = 0; probe < 32; ++probe) {
      const float azimuth = math::TWO_PI_F * probe / 32;
      const float y = -.95f + 1.9f * ((probe * 17 + frame) % 32) / 31;
      const float radius = sqrtf(1.0f - y * y);
      const math::Vector view{radius * cosf(azimuth), y,
                              radius * sinf(azimuth)};
      for (bool track_path : {false, true}) {
        Pullback::SurfaceResult actual, expected;
        const bool actual_value =
            try_radial_ripples(view, track_path, &tables, .375f, actual);
        tables.validity_ready = false;
        const bool expected_value =
            try_radial_ripples(view, track_path, &tables, .375f, expected);
        tables.validity_ready = true;
        HS_EXPECT_EQ(actual_value, expected_value);
        HS_EXPECT_EQ(std::memcmp(&actual, &expected, sizeof(actual)), 0);
        successes += actual_value;
      }
    }
  }
  HS_EXPECT_GT(successes, uint64_t{10000});
  prepare_radial_tables(params, state, tables);
  HS_EXPECT_FALSE(tables.validity_ready);
  RadialTables manual{};
  HS_EXPECT_FALSE(manual.validity_ready);
  manual.enabled = true;
  manual.count = 1;
  auto &group = manual.groups[0];
  group.center = math::Y_AXIS;
  group.cos_near = 1.0f;
  group.cos_far = -1.0f;
  group.previous.fill({0.0f, .1f});
  group.current.fill({0.0f, .1f});
  Pullback::SurfaceResult result;
  HS_EXPECT_TRUE(try_radial_ripples(math::X_AXIS, true, &manual, .5f, result));
  group.current[(RadialGroup::SAMPLES - 1) / 2].path = -1.0f;
  HS_EXPECT_FALSE(try_radial_ripples(math::X_AXIS, true, &manual, .5f, result));
}

/** @brief Bounds roundoff between independently evaluated radial endpoints.
 * @param strength Ripple strength.
 * @param a First path length.
 * @param b Second path length.
 * @return Absolute error allowance for the pair. */
inline float radial_endpoint_roundoff(float strength, float a, float b) {
  constexpr float UNIT = std::numeric_limits<float>::epsilon() * .5f;
  constexpr float ROUNDS =
      8 * Pullback::SphereAnimation::RIPPLE_WAVES_PER_BURST;
  constexpr float GAMMA = ROUNDS * UNIT / (1 - ROUNDS * UNIT);
  return 2 * GAMMA * std::max({strength, fabsf(a), fabsf(b)});
}

/** @brief Cached radial endpoints agree with independent bakes. */
inline void test_pullback_radial_ripple_endpoint_reuse() {
  using namespace Pullback::SphereAnimation;
  static RadialTables cached, fresh;
  ScratchScope scratch(scratch_arena_a);
  auto *sentinel = scratch_arena_a.make<uint32_t>(0x12345678u);
  const size_t offset = scratch_arena_a.get_offset();
  const auto check = [&](const BurstRippleParams &params,
                         const RippleState &state) {
    prepare_radial_tables(params, state, cached, true);
    HS_EXPECT_EQ(scratch_arena_a.get_offset(), offset);
    HS_EXPECT_EQ(*sentinel, 0x12345678u);
    fresh.enabled = false;
    prepare_radial_tables(params, state, fresh, true);
    HS_EXPECT_EQ(scratch_arena_a.get_offset(), offset);
    HS_EXPECT_EQ(*sentinel, 0x12345678u);
    HS_EXPECT_EQ(cached.enabled, fresh.enabled);
    HS_EXPECT_EQ(cached.count, fresh.count);
    HS_EXPECT_EQ(cached.validity_ready, fresh.validity_ready);
    if (fresh.validity_ready)
      HS_EXPECT_EQ(std::memcmp(cached.valid_cells.data(),
                               fresh.valid_cells.data(),
                               sizeof(cached.valid_cells)),
                   0);
    for (uint8_t group = 0; group < fresh.count; ++group) {
      const auto &actual = cached.groups[group];
      const auto &expected = fresh.groups[group];
      HS_EXPECT_EQ(
          std::memcmp(&actual.center, &expected.center, sizeof(actual.center)),
          0);
      HS_EXPECT_EQ(
          std::memcmp(&actual.cos_near, &expected.cos_near, sizeof(float)), 0);
      HS_EXPECT_EQ(
          std::memcmp(&actual.cos_far, &expected.cos_far, sizeof(float)), 0);
      HS_EXPECT_TRUE(actual.current_key.matches(expected.current_key));
#if defined(HS_TEST_FAST_MATH)
      for (size_t sample = 0; sample < actual.previous.size(); ++sample) {
        const auto &a = actual.previous[sample];
        const auto &b = expected.previous[sample];
        HS_EXPECT_EQ(a.path < 0, b.path < 0);
        if (b.path < 0) {
          HS_EXPECT_EQ(std::memcmp(&a, &b, sizeof(a)), 0);
          continue;
        }
        const float error =
            radial_endpoint_roundoff(params.strength, a.path, b.path);
        HS_EXPECT_NEAR(a.angle, b.angle, error);
        HS_EXPECT_NEAR(a.path, b.path, error);
      }
#else
      HS_EXPECT_EQ(std::memcmp(actual.previous.data(), expected.previous.data(),
                               sizeof(actual.previous)),
                   0);
#endif
      HS_EXPECT_EQ(std::memcmp(actual.current.data(), expected.current.data(),
                               sizeof(actual.current)),
                   0);
    }
  };
  for (bool randomize : {false, true}) {
    cached.enabled = false;
    BurstRippleParams params;
    params.period = 143.0f;
    params.burst_rate = 1.0f / 64.0f;
    RippleState state;
    state.seed = 149502542u;
    uint32_t random = 0x719463a5u;
    const auto next = [&]() {
      xorshift32(random);
      return static_cast<float>(random & 0xffffffu) / 16777216.0f;
    };
    for (int frame = 0; frame < 600; ++frame) {
      if (randomize && frame % 29 == 0) {
        params.period = 60.0f + 83.0f * next();
        params.strength = 0.01f + 0.14f * next();
        params.decay = 5.0f * next();
        params.thickness = 0.7f + 0.7f * next();
        params.burst_rate = (1.0f + next()) / 128.0f;
        params.burst_size = static_cast<uint8_t>(4.0f * next());
        params.random_center = static_cast<uint8_t>(next() >= 0.5f);
        params.center_azimuth = math::TWO_PI_F * next();
        params.center_polar = math::PI_F * next();
        state.seed = random;
      }
      if (randomize && frame % 83 == 0)
        for (auto &wave : state.waves)
          wave.age += 0.25f;
      if (randomize && frame % 101 == 0)
        for (int skipped = 0; skipped < 7; ++skipped)
          advance_ripple(state, params);
      advance_ripple(state, params);
      check(params, state);
      if (randomize && frame % 47 == 0) {
        auto unsupported = params;
        unsupported.thickness = 0.1f;
        check(unsupported, state);
        check(params, state);
      }
    }
  }
  cached.enabled = false;
  BurstRippleParams params;
  params.period = 143.0f;
  RippleState reordered;
  reordered.burst_count = 4;
  for (uint32_t burst = 0; burst < 4; ++burst)
    reordered.waves[burst * 4] = {20.0f * (burst + 1), burst};
  check(params, reordered);
  for (uint32_t burst = 0; burst < 4; ++burst)
    reordered.waves[burst * 4].age = 81.0f - 20.0f * burst;
  check(params, reordered);

  for (int control = 0; control < 4; ++control) {
    cached.enabled = false;
    params = {};
    params.period = 143.0f;
    reordered.waves[0] = {40.0f, 0};
    check(params, reordered);
    advance_ripple(reordered, params);
    switch (control) {
    case 0:
      params.period = 142.0f;
      break;
    case 1:
      params.strength = 0.125f;
      break;
    case 2:
      params.decay = 0.2f;
      break;
    case 3:
      params.thickness = 0.8f;
      break;
    }
    check(params, reordered);
  }
}

/** @brief Shifted endpoints reuse matching samples until the wave shape changes. */
inline void test_pullback_radial_endpoint_shift_reuse() {
  using namespace Pullback::SphereAnimation;
  static RadialTables cached;
  for (bool change_shape : {false, true}) {
    cached.enabled = false;
    BurstRippleParams params;
    params.period = 143.0f;
    RippleState state;
    state.burst_count = 1;
    state.waves[0] = {40.0f, 0};
    prepare_radial_tables(params, state, cached, true);
    HS_EXPECT_EQ(cached.count, uint8_t{1});
    constexpr float SENTINEL = 1234.0f;
    for (size_t sample = 0; sample < cached.groups[0].current.size(); ++sample)
      cached.groups[0].current[sample] = {SENTINEL + float(sample),
                                          SENTINEL + 2 * float(sample)};
    const auto expected = cached.groups[0].current;
    advance_ripple(state, params);
    if (change_shape)
      params.strength = 0.125f;
    prepare_radial_tables(params, state, cached, true);
    const auto shift_cells = static_cast<size_t>(cached.phase_step_cells);
    if (change_shape)
      HS_EXPECT_NE(cached.groups[0].previous[shift_cells].angle, SENTINEL);
    else {
      for (size_t i = 0; i < shift_cells; ++i)
        HS_EXPECT_LT(cached.groups[0].previous[i].path, 0.0f);
      HS_EXPECT_EQ(
          std::memcmp(cached.groups[0].previous.data() + shift_cells,
                      expected.data(),
                      (expected.size() - shift_cells) * sizeof(RadialTransfer)),
          0);
    }
  }
}

/** @brief Radial curve keys require identical shapes, wave counts and ages. */
inline void test_pullback_radial_curve_key_matches() {
  using Pullback::SphereAnimation::RadialCurveKey;
  RadialCurveKey key{{80.0f, 0.15f, 0.1f, 0.7f}, {20.0f, 4.0f}, 2};
  HS_EXPECT_TRUE(key.matches(key));
  for (size_t scalar = 0; scalar < key.shape.size(); ++scalar) {
    auto different = key;
    different.shape[scalar] = std::nextafter(key.shape[scalar], 1000.0f);
    HS_EXPECT_FALSE(key.matches(different));
  }
  for (uint8_t wave = 0; wave < key.count; ++wave) {
    auto different = key;
    different.ages[wave] = std::nextafter(key.ages[wave], 1000.0f);
    HS_EXPECT_FALSE(key.matches(different));
  }
  auto different = key;
  --different.count;
  HS_EXPECT_FALSE(key.matches(different));
  different = key;
  different.ages[0] = -0.0f;
  key.ages[0] = 0.0f;
  HS_EXPECT_FALSE(key.matches(different));
}

/** @brief Radial endpoints reproduce an analytic single-wave crest. */
inline void test_pullback_radial_ripple_crest() {
  using namespace Pullback::SphereAnimation;
  BurstRippleParams params;
  params.period = 80.0f;
  params.decay = 0.0f;
  params.random_center = 0;
  params.center_polar = 0.0f;
  RippleState state;
  state.burst_count = 1;
  state.waves[0] = {40.0f, 0};
  static RadialTables tables;
  prepare_radial_tables(params, state, tables);
  HS_EXPECT_TRUE(tables.enabled);
  HS_EXPECT_EQ(tables.count, 1);
  auto prepared = prepare_ripples(params, state);
  const auto result =
      radial_ripples(math::X_AXIS, prepared, true, &tables, 1.0f);
  // Half-way through its period the wave carries half its strength.
  const float crest = 0.5f * params.strength;
  HS_EXPECT_VEC(result.sphere, math::Vector(cosf(crest), -sinf(crest), 0.0f),
                1e-6f);
  HS_EXPECT_NEAR(result.path_length, crest, 1e-6f);
  const auto untracked =
      radial_ripples(math::X_AXIS, prepared, false, &tables, 1.0f);
  HS_EXPECT_EQ(untracked.sphere.x, result.sphere.x);
  HS_EXPECT_EQ(untracked.sphere.y, result.sphere.y);
  HS_EXPECT_EQ(untracked.path_length, 0.0f);
}

/** @brief Unsupported clocks and narrow wavelets retain grouped evaluation. */
inline void test_pullback_radial_ripple_fallback() {
  using namespace Pullback::SphereAnimation;
  BurstRippleParams params;
  RippleState state;
  state.burst_count = 1;
  state.waves[0] = {20.0f, 0};
  static RadialTables tables;
  for (bool narrow : {false, true}) {
    params.period = narrow ? 80.0f : 30.0f;
    params.thickness = narrow ? 0.1f : 0.7f;
    prepare_radial_tables(params, state, tables);
    HS_EXPECT_FALSE(tables.enabled);
    auto prepared = prepare_ripples(params, state);
    const math::Vector view = math::Vector(0.4f, 0.5f, 0.6f).normalized();
    const auto expected = grouped_ripples(view, prepared, true);
    const auto result = radial_ripples(view, prepared, true, &tables, 1.0f);
    HS_EXPECT_VEC(result.sphere, expected.sphere, 0.0f);
    HS_EXPECT_EQ(result.path_length, expected.path_length);
  }
  params = {};
  prepare_radial_tables(params, RippleState{}, tables);
  HS_EXPECT_TRUE(tables.enabled);
  HS_EXPECT_EQ(tables.count, 0);
  PreparedRipples empty;
  const auto identity =
      radial_ripples(math::X_AXIS, empty, true, &tables, 1.0f);
  HS_EXPECT_EQ(identity.sphere.x, 1.0f);
  HS_EXPECT_EQ(identity.path_length, 0.0f);
}

/** @brief Radial rejection resolves the whole original input exactly once. */
inline void test_pullback_radial_ripple_lazy_fallback() {
  using namespace Pullback::SphereAnimation;
  static RadialTables tables;
  tables.enabled = true;
  tables.count = 2;
  for (auto &group : tables.groups) {
    group.cos_near = 1.0f;
    group.cos_far = -1.0f;
    group.previous.fill({0.2f, 0.2f});
    group.current.fill({0.2f, 0.2f});
  }
  tables.groups[0].center = math::Y_AXIS;
  tables.groups[1].center = math::Z_AXIS;
  const Pullback::SurfaceResult EXPECTED{math::Vector(0.2f, 0.3f, 0.4f), 0.75f};
  int calls = 0;
  math::Vector input = math::X_AXIS;
  const auto fallback = [&](const math::Vector &original) {
    ++calls;
    HS_EXPECT_EQ(original, input);
    return EXPECTED;
  };
  const auto check_fallback = [&](const RadialTables *view) {
    calls = 0;
    const auto result = radial_ripples(input, true, view, 0.5f, fallback);
    HS_EXPECT_EQ(calls, 1);
    HS_EXPECT_EQ(result.sphere, EXPECTED.sphere);
    HS_EXPECT_EQ(result.path_length, EXPECTED.path_length);
  };
  check_fallback(nullptr);
  tables.enabled = false;
  check_fallback(&tables);
  tables.enabled = true;
  tables.groups[1].current.fill({0.2f, -1.0f});
  check_fallback(&tables);
  tables.count = 1;
  input = math::Y_AXIS;
  check_fallback(&tables);
  input = 2.0f * math::X_AXIS;
  check_fallback(&tables);
  input = math::X_AXIS;
  calls = 0;
  const auto result = radial_ripples(input, true, &tables, 0.5f, fallback);
  HS_EXPECT_EQ(calls, 0);
  HS_EXPECT_GT((result.sphere - input).length(), 0.1f);
}

/** @brief Single-value resource for keyed frame lookups. */
template <typename Value> struct RippleTestResource {
  Value value; /**< Resource shared by all keys. */
  /** @return The stored resource for any key. */
  template <auto Key> const Value &get() const { return value; }
};
/** @brief Burst state with an optional radial table view. */
struct RippleTestClock : Pullback::SphereAnimation::RippleState {
  /** Borrowed radial lookup tables, if available. */
  const Pullback::SphereAnimation::RadialTables *radial_tables = nullptr;
  /** Interpolation fraction, negative when unavailable. */
  float radial_fraction = -1.0f;
};
/** @brief Frame inputs for burst ripple preparation. */
struct RippleTestFrame {
  /** Burst parameters for the frame. */
  RippleTestResource<Pullback::SphereAnimation::BurstRippleParams> params;
  /** Wave clock and radial lookup state. */
  RippleTestResource<RippleTestClock> resources;
};
/** @brief Binds surface preparation to the test frame. */
struct RippleTestBinding {
  using FrameState = RippleTestFrame; /**< Provider input frame. */
};
/** @brief Burst ripple provider with path tracking. */
using RippleTestProvider = Pullback::SurfaceProvider<
    RippleTestBinding, Pullback::SphereAnimation::BurstRippleParams, true>;
/** @brief Provider overriding preparation to suppress all waves. */
struct CustomRippleTestProvider : RippleTestProvider {
  static inline int calls = 0; /**< Preparation calls since reset. */
  /** @param frame Burst parameters and wave state.
   * @return Prepared ripples with no active waves. */
  static auto prepare(const FrameState &frame) {
    ++calls;
    auto prepared = RippleTestProvider::prepare(frame);
    prepared.count = 0;
    return prepared;
  }
};
/** @brief Standalone provider forwarding exact burst preparation. */
struct GenericRippleTestProvider {
  using Binding = RippleTestBinding;  /**< Test frame binding. */
  using FrameState = RippleTestFrame; /**< Provider input frame. */
  /** @param frame Burst parameters and wave state.
   * @return Exact ripples for the frame. */
  static auto prepare(const FrameState &frame) {
    return RippleTestProvider::prepare(frame);
  }
  /** @return True for every frame to request path tracking. */
  static bool path_length_required(const FrameState &) { return true; }
};

/** @brief Only owned usable radial views defer exact column preparation. */
inline void test_pullback_ripple_lazy_preparation() {
  using namespace Pullback::SphereAnimation;
  using Policy = Pullback::Surface::BurstRipple<RippleTestProvider>;
  using Custom = Pullback::Surface::BurstRipple<CustomRippleTestProvider>;
  using Generic = Pullback::Surface::BurstRipple<GenericRippleTestProvider>;
  using ExactBinding = Pullback::Binding<RippleTestFrame>;
  using Untracked = Pullback::Surface::BurstRipple<
      Pullback::SurfaceProvider<ExactBinding, BurstRippleParams, false>>;
  using Tracked = Pullback::Surface::BurstRipple<
      Pullback::SurfaceProvider<ExactBinding, BurstRippleParams, true>>;
  static_assert(std::is_same_v<Untracked::Prepared, SupportedRipples>);
  static_assert(std::is_same_v<Tracked::Prepared, SupportedRipples>);
  static_assert(std::is_same_v<Policy::Prepared, Policy::RadialColumn>);
  static_assert(Policy::LAZY_RADIAL_PREPARE);
  static_assert(!Custom::LAZY_RADIAL_PREPARE);
  static_assert(!Generic::LAZY_RADIAL_PREPARE);
  static_assert(Policy::APPROXIMATE);
  static_assert(Pullback::Detail::bound_approximation_wellformed<Policy>());
  static_assert(!Untracked::APPROXIMATE && !Tracked::APPROXIMATE);
  static_assert(!Custom::APPROXIMATE && !Generic::APPROXIMATE);
  static_assert(Pullback::Detail::bound_approximation_wellformed<Untracked>());
  static_assert(std::is_same_v<Custom::Prepared, PreparedRipples>);
  static_assert(std::is_same_v<Generic::Prepared, PreparedRipples>);
  RippleTestFrame frame;
  auto &params = frame.params.value;
  auto &clock = frame.resources.value;
  params.period = 80.0f;
  params.random_center = 0;
  params.center_polar = 0.0f;
  clock.burst_count = 1;
  clock.waves[0] = {40.0f, 0};
  static RadialTables tables;
  prepare_radial_tables(params, clock, tables);
  clock.radial_tables = &tables;
  clock.radial_fraction = 0.5f;
  const auto prepared = Policy::prepare(frame);
  HS_EXPECT_FALSE(prepared.exact.has_value());
  const auto deferred_copy = prepared;
  HS_EXPECT_FALSE(deferred_copy.exact.has_value());
  const auto exact = RippleTestProvider::prepare(frame);
  const auto expected =
      radial_ripples(math::X_AXIS, exact, true, &tables, 0.5f);
  const auto result = Policy::apply(math::X_AXIS, frame, prepared);
  HS_EXPECT_EQ(result.sphere, expected.sphere);
  HS_EXPECT_EQ(result.path_length, expected.path_length);
  HS_EXPECT_FALSE(prepared.exact.has_value());
  const auto custom_intact = Custom::prepare(frame);
  HS_EXPECT_EQ(Custom::apply(math::X_AXIS, frame, custom_intact).sphere,
               math::X_AXIS);
  tables.groups[0].current.fill({0.0f, -1.0f});
  const auto fallback = Policy::apply(math::X_AXIS, frame, prepared);
  const auto grouped = grouped_ripples(math::X_AXIS, exact, true);
  HS_EXPECT_EQ(fallback.sphere, grouped.sphere);
  HS_EXPECT_EQ(fallback.path_length, grouped.path_length);
  HS_EXPECT_TRUE(prepared.exact.has_value());
  const auto cached_copy = prepared;
  HS_EXPECT_TRUE(cached_copy.exact.has_value());
  const auto cached_fallback =
      Policy::apply(math::X_AXIS, RippleTestFrame{}, cached_copy);
  HS_EXPECT_EQ(cached_fallback.sphere, grouped.sphere);
  HS_EXPECT_EQ(cached_fallback.path_length, grouped.path_length);
  tables.groups[0].current.fill({0.0f, 0.0f});
  const auto resumed = Policy::apply(math::X_AXIS, frame, prepared);
  const auto radial = radial_ripples(math::X_AXIS, exact, true, &tables, 0.5f);
  HS_EXPECT_EQ(resumed.sphere, radial.sphere);
  HS_EXPECT_EQ(resumed.path_length, radial.path_length);
  CustomRippleTestProvider::calls = 0;
  const auto custom = Custom::prepare(frame);
  HS_EXPECT_EQ(CustomRippleTestProvider::calls, 1);
  HS_EXPECT_EQ(custom.count, 0);
  HS_EXPECT_EQ(Custom::apply(math::X_AXIS, frame, custom).sphere, math::X_AXIS);
  HS_EXPECT_EQ(CustomRippleTestProvider::calls, 1);
  HS_EXPECT_EQ(Generic::prepare(frame).count, exact.count);
  HS_EXPECT_EQ(Generic::apply(math::X_AXIS, frame, exact).sphere,
               grouped.sphere);
  {
    clock.radial_fraction = -1.0f;
    const auto endpoint = Policy::prepare(frame);
    HS_EXPECT_TRUE(endpoint.exact.has_value());
    HS_EXPECT_EQ(endpoint.exact->count, exact.count);
    HS_EXPECT_EQ(Policy::apply(math::X_AXIS, frame, endpoint).sphere,
                 grouped.sphere);
  }
  clock.radial_fraction = 0.5f;
  tables.enabled = false;
  HS_EXPECT_TRUE(Policy::prepare(frame).exact.has_value());
  tables.enabled = true;
  clock.radial_tables = nullptr;
  HS_EXPECT_TRUE(Policy::prepare(frame).exact.has_value());
}
/// Declared direction bound of the radial tables.
inline constexpr float RADIAL_DIRECTION_LIMIT =
    Pullback::Surface::RIPPLE_RADIAL_TABLE_METRICS[0].limit;
/// Declared path-length bound of the radial tables.
inline constexpr float RADIAL_PATH_LIMIT =
    Pullback::Surface::RIPPLE_RADIAL_TABLE_METRICS[1].limit;

/** @brief Cached ripple geometry stays subpixel across column times. */
inline void test_pullback_radial_ripple_geometry() {
  using namespace Pullback::SphereAnimation;
  BurstRippleParams params;
  params.period = 91.48529f;
  params.decay = 0.2f;
  params.burst_rate = 1.0f / 128.0f;
  RippleState state;
  state.seed = 149502542u;
  static RadialTables tables;
  int admitted = 0;
  for (int frame = 0; frame < 300; ++frame) {
    advance_ripple(state, params);
    prepare_radial_tables(params, state, tables);
    for (float fraction : {0.0f, 0.5f, 1.0f}) {
      auto sampled = state;
      rewind_wave_ages(sampled.waves, 1, fraction);
      auto prepared = prepare_ripples(params, sampled);
      for (int i = 0; i < 32; ++i) {
        const math::Vector view = math::fib_spiral(32, 0.5f, i);
        const auto expected = grouped_ripples(view, prepared, true);
        Pullback::SurfaceResult cached;
        if (try_radial_ripples(view, true, &tables, fraction, cached) &&
            cached.path_length > 0)
          ++admitted;
        const auto result =
            radial_ripples(view, prepared, true, &tables, fraction);
        HS_EXPECT_TRUE(std::isfinite(result.path_length));
        HS_EXPECT_GE(result.path_length, 0.0f);
        HS_EXPECT_NEAR(math::dot(result.sphere, result.sphere), 1.0f, 1e-5f);
        HS_EXPECT_LE((result.sphere - expected.sphere).length(),
                     RADIAL_DIRECTION_LIMIT);
        HS_EXPECT_NEAR(result.path_length, expected.path_length,
                       RADIAL_PATH_LIMIT);
      }
    }
  }
  HS_EXPECT_GT(admitted, 0);
}

/** @brief High travel under spatial decay restarts exact kernels at the attack knee. */
inline void test_pullback_radial_decay_attack() {
  using namespace Pullback::SphereAnimation;
  BurstRippleParams params;
  params.period = 74.1969528f;
  params.thickness = 1.02380848f;
  params.decay = 3.73547459f;
  params.burst_rate = 0.00831206888f;
  RippleState state;
  state.seed = 274641170;
  while (state.frames < 297)
    advance_ripple(state, params);
  static RadialTables tables;
  prepare_radial_tables(params, state, tables, true);
  constexpr float FRACTION = 0.0424213409f;
  const math::Vector view{0.563029408f, 0.181571007f, 0.806244254f};
  Pullback::SurfaceResult rejected;
  HS_EXPECT_FALSE(try_radial_ripples(view, true, &tables, FRACTION, rejected));
  rewind_wave_ages(state.waves, 1, FRACTION);
  const auto waves = prepare_ripples(params, state);
  const auto expected = grouped_ripples(view, waves, true);
  const auto actual = radial_ripples(view, waves, true, &tables, FRACTION);
  HS_EXPECT_EQ(actual.sphere, expected.sphere);
  HS_EXPECT_EQ(actual.path_length, expected.path_length);
}

/** @brief Radial geometry and travel stay within budget near overlapping burst edges. */
inline void test_pullback_radial_ripple_path_boundary() {
  using namespace Pullback::SphereAnimation;
  struct Probe {
    uint32_t seed, frame;
    size_t group;
    float period, fraction;
    bool near_edge;
  };
  constexpr Probe PROBES[] = {
      {149502542u, 376, 2, 143.0f, 0.5f, false},
      {2909304411u, 266, 0, 97.46764f, 0.75f, true},
  };

  BurstRippleParams params;
  params.thickness = 0.7f;
  params.decay = 0.0f;
  params.burst_rate = 1.0f / 64.0f;
  static RadialTables tables;
  for (const auto &probe : PROBES) {
    HS_CONTEXT("seed", probe.seed);
    HS_CONTEXT("frame", probe.frame);
    params.period = probe.period;
    RippleState state;
    state.seed = probe.seed;
    while (state.frames < probe.frame)
      advance_ripple(state, params);
    prepare_radial_tables(params, state, tables, true);
    HS_EXPECT_TRUE(tables.enabled);
    HS_EXPECT_LT(probe.group, tables.count);
    if (probe.group >= tables.count)
      continue;

    rewind_wave_ages(state.waves, 1, probe.fraction);
    const auto prepared = prepare_ripples(params, state);
    const auto &group = tables.groups[probe.group];
    if (!probe.near_edge)
      HS_EXPECT_GT(group.cos_far, -0.95f);
    const float cosine =
        probe.near_edge ? group.cos_near - 1e-4f : group.cos_far + 1e-4f;
    const auto axis =
        fabsf(group.center.y) < 0.9f ? math::Y_AXIS : math::X_AXIS;
    const auto tangent = math::cross(group.center, axis).normalized();
    const auto bitangent = math::cross(group.center, tangent).normalized();
    int admitted = 0;
    for (int i = probe.near_edge ? 31 : 0; i < 32; ++i) {
      HS_CONTEXT("bearing index", i);
      const float angle = i * math::TWO_PI_F / 32.0f;
      const auto bearing = tangent * cosf(angle) + bitangent * sinf(angle);
      const auto view =
          group.center * cosine + bearing * sqrtf(1.0f - cosine * cosine);
      Pullback::SurfaceResult actual;
      if (!try_radial_ripples(view, true, &tables, probe.fraction, actual))
        continue;
      ++admitted;
      const auto expected = grouped_ripples(view, prepared, true);
      HS_EXPECT_LE((actual.sphere - expected.sphere).length(),
                   RADIAL_DIRECTION_LIMIT);
      HS_EXPECT_NEAR(actual.path_length, expected.path_length,
                     RADIAL_PATH_LIMIT);
    }
    HS_EXPECT_GT(admitted, 0);
  }
}

} // namespace hs_test::pullback_tests
