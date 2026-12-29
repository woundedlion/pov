/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Driver animation tests.
 */
#pragma once

#include "core/animation/animation.h"
#include "tests/test_harness.h"
#include "tests/animation/canvas_fixture.h"
#include "tests/animation/lerp_fixture.h"
#include <cmath>
#include <limits>
#include <type_traits>

namespace hs_test::animation_tests {

// ============================================================================
// Driver
// ============================================================================

static_assert(
    !std::is_constructible_v<Animation::Driver, float &, float, float>);
static_assert(
    !std::is_constructible_v<Animation::Driver, float &, const float *, bool>);
static_assert(
    std::is_constructible_v<Animation::Driver, float &, const float *, int>);

/**
 * @brief Verifies a wrapping Driver adds its per-frame increment each step and
 * wraps back into [0,1) when it reaches 1.
 */
inline void test_driver_increments_and_wraps() {
  float v = 0.0f;
  Animation::Driver d(v, 0.25f);
  d.step(fake_canvas());
  HS_EXPECT_NEAR(v, 0.25f, 1e-5f);
  d.step(fake_canvas());
  d.step(fake_canvas());
  HS_EXPECT_NEAR(v, 0.75f, 1e-5f);
  d.step(fake_canvas()); // 1.0 -> wraps to 0.0
  HS_EXPECT_NEAR(v, 0.0f, 1e-5f);
  HS_EXPECT_NEAR(d.get_mutant(), 0.0f, 1e-5f);
}

/** @brief Paused parameter animations resume on their first frame. */
inline void test_param_animation_pause_gate() {
  bool paused = true;
  float fixed = 0.0f, live = 0.0f, mutated = 0.0f;
  const float speed = 0.5f;
  Lerpable subject, start, target{1.0f};
  Animation::Driver fixed_driver(fixed, 0.25f, {.paused = &paused});
  Animation::Driver live_driver(live, &speed, 0.5f, {.paused = &paused});
  Animation::Mutation mutation(mutated, [](float t) { return t; }, 4,
                               math::ease_linear, {.paused = &paused});
  Animation::Lerp lerp(subject, start, target, 4, math::ease_linear,
                       {.paused = &paused});

  auto check = [&](auto &animation, const float &value) {
    paused = true;
    animation.step(fake_canvas());
    HS_EXPECT_EQ(value, 0.0f);
    HS_EXPECT_FALSE(animation.done());
    paused = false;
    animation.step(fake_canvas());
    HS_EXPECT_EQ(value, 0.25f);
  };
  check(fixed_driver, fixed);
  check(live_driver, live);
  check(mutation, mutated);
  check(lerp, subject.value);
}

/**
 * @brief Verifies a non-wrapping Driver accumulates its increment past 1
 * without bound.
 */
inline void test_driver_no_wrap_accumulates() {
  float v = 0.0f;
  Animation::Driver d(v, 0.5f, {.wrap = false});
  for (int i = 0; i < 5; ++i)
    d.step(fake_canvas());
  HS_EXPECT_NEAR(v, 2.5f, 1e-5f);
}

/** @brief A non-finite speed update keeps the last good increment. */
inline void test_driver_set_speed_ignores_non_finite() {
  float v = 0.0f;
  Animation::Driver d(v, 0.25f, {.wrap = false});
  d.set_speed(std::numeric_limits<float>::quiet_NaN());
  HS_EXPECT_NEAR(d.get_speed(), 0.25f, 1e-5f);
  d.step(fake_canvas());
  HS_EXPECT_NEAR(v, 0.25f, 1e-5f);

  d.set_speed(std::numeric_limits<float>::infinity());
  HS_EXPECT_NEAR(d.get_speed(), 0.25f, 1e-5f);
  d.set_speed(0.5f);
  d.step(fake_canvas());
  HS_EXPECT_NEAR(v, 0.75f, 1e-5f);
}

/** @brief A live Driver holds its value until the first finite speed. */
inline void test_driver_initial_nan_source() {
  float v = 0.25f;
  float slider = std::numeric_limits<float>::quiet_NaN();
  Animation::Driver d(v, &slider, 0.5f);
  d.step(fake_canvas());
  HS_EXPECT_TRUE(std::isfinite(v));
  HS_EXPECT_EQ(v, 0.25f);

  slider = 0.5f;
  d.step(fake_canvas());
  HS_EXPECT_EQ(v, 0.5f);
}

/** @brief A live Driver resumes scaled slider updates after a NaN frame. */
inline void test_driver_nan_source_does_not_poison() {
  float v = 0.0f;
  float slider = 0.5f;
  Animation::Driver d(v, &slider, 0.5f);
  d.step(fake_canvas());
  HS_EXPECT_NEAR(v, 0.25f, 1e-5f);

  slider = std::numeric_limits<float>::quiet_NaN();
  d.step(fake_canvas());
  HS_EXPECT_TRUE(std::isfinite(v));
  HS_EXPECT_NEAR(v, 0.5f, 1e-5f);

  slider = 0.25f;
  d.step(fake_canvas());
  HS_EXPECT_NEAR(v, 0.625f, 1e-5f);
}

} // namespace hs_test::animation_tests
