/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Path::get_point sampling tests.
 */
#pragma once

#include "core/animation/animation.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "tests/vec_test_util.h"

namespace hs_test::animation_tests {

// ============================================================================
// Path::get_point
// ============================================================================

/** @brief Path eases the sample fraction before scaling it to the domain. */
inline void test_path_append_segment_applies_easing() {
  constexpr int SAMPLES = 4;
  constexpr float DOMAIN_SCALE = 3.0f;
  Path<SAMPLES + 1> path;
  path.append_segment([](float t) { return math::Vector(t, 0, 0); },
                      DOMAIN_SCALE, SAMPLES, [](float t) { return t * t; });
  for (int i = 0; i <= SAMPLES; ++i) {
    const float t = static_cast<float>(i) / SAMPLES;
    HS_EXPECT_EQ(path.get_point(t).x, t * t * DOMAIN_SCALE);
  }
}

/** @brief Verifies adjacent segments share their boundary sample and interpolate linearly. */
inline void test_path_adjacent_segments_fill_exact_capacity() {
  Path<5> path;
  path.append_segment([](float t) { return math::Vector(t, 0, 0); }, 2.0f, 2,
                      math::ease_linear);
  path.append_segment([](float t) { return math::Vector(2.0f + t, 0, 0); },
                      2.0f, 2, math::ease_linear);
  for (int i = 0; i < 5; ++i)
    HS_EXPECT_NEAR(path.get_point(i * 0.25f).x, static_cast<float>(i), 1e-6f);
  HS_EXPECT_NEAR(path.get_point(0.0625f).x, 0.25f, 1e-6f);
}

/**
 * @brief Verifies an empty Path returns the origin for any t (the no-points
 * guard).
 */
inline void test_path_empty_returns_origin() {
  Path<32> p;
  math::Vector v = p.get_point(0.0f);
  HS_EXPECT_VEC(v, math::Vector(0.0f, 0.0f, 0.0f), 0.0f);
  math::Vector v1 = p.get_point(1.0f);
  HS_EXPECT_NEAR(v1.x, 0.0f, 0.0f);
}

/**
 * @brief Verifies get_point hits the exact endpoints at t=0/1, clamps to back()
 * past t=1 and to front() below t=0, and interpolates linearly between samples.
 */
inline void test_path_endpoints_and_clamp() {
  Path<32> p;
  p.append_segment(
      [](float s) {
        return math::Vector(1.0f + s, 2.0f + 2.0f * s, 3.0f * s - 2.0f);
      },
      1.0f, 4, math::ease_linear);

  math::Vector start = p.get_point(0.0f);
  HS_EXPECT_VEC(start, math::Vector(1.0f, 2.0f, -2.0f), 1e-5f);

  math::Vector end = p.get_point(1.0f);
  HS_EXPECT_VEC(end, math::Vector(2.0f, 4.0f, 1.0f), 1e-5f);

  math::Vector over = p.get_point(2.0f);
  HS_EXPECT_VEC(over, end, 1e-5f);

  // Only the clamp keeps this out of a negative float->size_t cast.
  math::Vector under = p.get_point(-1.0f);
  HS_EXPECT_VEC(under, start, 1e-5f);

  math::Vector mid = p.get_point(0.5f);
  HS_EXPECT_VEC(mid, math::Vector(1.5f, 3.0f, -0.5f), 1e-5f);

  math::Vector between = p.get_point(0.3125f);
  HS_EXPECT_VEC(between, math::Vector(1.3125f, 2.625f, -1.0625f), 1e-5f);
}

/**
 * @brief Verifies collapse() reduces the path to its last point; get_point then
 * returns it for any t.
 */
inline void test_path_collapse_keeps_last() {
  Path<32> p;
  p.append_segment(
      [](float s) {
        return math::Vector(1.0f + s, 2.0f + 2.0f * s, 3.0f * s - 2.0f);
      },
      1.0f, 4, math::ease_linear);
  math::Vector last_before = p.get_point(1.0f);
  p.collapse();
  math::Vector a = p.get_point(0.0f);
  math::Vector b = p.get_point(1.0f);
  HS_EXPECT_VEC(a, last_before, 1e-5f);
  HS_EXPECT_VEC(b, last_before, 1e-5f);
}

} // namespace hs_test::animation_tests
