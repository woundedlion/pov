/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Math vectors, matrices, lenses, complex projections, wrapping, hashing, and noise.
 */
#pragma once
#include <complex>

#include "core/math/scalar_noise.h"
#include "core/math/scalar_kernels.h"
#include "core/math/3dmath.h"
#include "core/math/4dmath.h"
#include "core/math/lenses.h"
#include "core/math/cube_projection.h"
#include "core/math/mobius.h"
#include "core/math/projection_patterns.h"
#include "core/math/rotate.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "tests/vec_test_util.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <numbers>
#include <vector>

namespace hs_test {
namespace math3d_tests {

// ============================================================================
// Projection patterns
// ============================================================================

/**
 * @brief Projection patterns stay finite and bounded across the sampled
 * domain.
 */
inline void test_projection_pattern_bounds() {
  constexpr float LIMIT = projections::STEREO_PATTERN_ARG_LIMIT;
  for (const math::Complex input :
       {math::Complex(5000.0f, -5000.0f),
        math::Complex(-projections::STEREO_INF, projections::STEREO_INF)}) {
    const auto args = projections::stereo_pattern_args(input, 20.0f);
    HS_EXPECT_EQ(args.re, input.re < 0.0f ? -LIMIT : LIMIT);
    HS_EXPECT_EQ(args.im, input.im < 0.0f ? -LIMIT : LIMIT);
  }
  const auto interior = projections::stereo_pattern_args({2.0f, -3.0f}, 4.0f);
  HS_EXPECT_EQ(interior.re, 8.0f);
  HS_EXPECT_EQ(interior.im, -12.0f);
  HS_EXPECT_EQ(projections::pole_attenuation(0.0f, 2.0f), 1.0f);
  float previous = 1.0f;
  for (float radius_sq : {1.0f, 4.0f, 100.0f}) {
    const float attenuation = projections::pole_attenuation(radius_sq, 2.0f);
    HS_EXPECT_LT(attenuation, previous);
    HS_EXPECT_GT(attenuation, 0.0f);
    previous = attenuation;
    HS_EXPECT_TRUE(
        std::isfinite(projections::pole_attenuation(radius_sq, 0.0f)));
    HS_EXPECT_TRUE(std::isfinite(
        projections::pole_normalize_pattern(-1.0f, radius_sq, 0.0f)));
  }
  HS_EXPECT_EQ(projections::pole_attenuation(4.0f, 2.0f), 0.5f);
  HS_EXPECT_EQ(projections::pole_normalize_pattern(1.0f, 0.0f, 0.0f), 1.0f);
  HS_EXPECT_EQ(projections::pole_normalize_pattern(1.0f, 4.0f, 2.0f), 0.75f);
}

// ============================================================================
// Constants
// ============================================================================

/**
 * @brief Pins the mathematical constants (golden ratio, pi) to their
 *        expected values.
 */
inline void test_constants() {
  HS_EXPECT_NEAR(math::PHI, 1.61803398f, 1e-6f);
  HS_EXPECT_NEAR(math::INV_PHI, 0.6180339887f, 1e-7f);
  HS_EXPECT_NEAR(math::PI_F, 3.14159265f, 1e-5f);
}

// ============================================================================
// Scalar kernels
// ============================================================================

/**
 * @brief Cubic smoothing saturates outside its range and gives the pinned
 * interior ramp.
 */
inline void test_cubic_kernel_and_smooth_ramp() {
  HS_EXPECT_EQ(math::cubic_kernel(-1.0f), 0.0f);
  HS_EXPECT_EQ(math::cubic_kernel(0.0f), 0.0f);
  HS_EXPECT_EQ(math::cubic_kernel(0.25f), 0.15625f);
  HS_EXPECT_EQ(math::cubic_kernel(0.5f), 0.5f);
  HS_EXPECT_EQ(math::cubic_kernel(0.75f), 0.84375f);
  HS_EXPECT_EQ(math::cubic_kernel(1.0f), 1.0f);
  HS_EXPECT_EQ(math::cubic_kernel(2.0f), 1.0f);
  HS_EXPECT_EQ(math::smooth_ramp(2.0f, 6.0f, 3.0f), 0.15625f);
  HS_EXPECT_EQ(math::smooth_ramp(2.0f, 6.0f, -1.0f), 0.0f);
  HS_EXPECT_EQ(math::smooth_ramp(2.0f, 6.0f, 9.0f), 1.0f);
  HS_EXPECT_EQ(math::smooth_ramp(6.0f, 2.0f, 3.0f), 0.84375f);
}

/**
 * @brief Verifies the smootherstep kernel: fixed points, clamping outside
 *        [0,1], monotonicity, and flat (C2) endpoints.
 */
inline void test_quintic_kernel() {
  HS_EXPECT_NEAR(math::quintic_kernel(0.0f), 0.0f, 1e-6f);
  HS_EXPECT_NEAR(math::quintic_kernel(1.0f), 1.0f, 1e-6f);
  HS_EXPECT_NEAR(math::quintic_kernel(0.5f), 0.5f, 1e-6f);

  HS_EXPECT_NEAR(math::quintic_kernel(-1.0f), 0.0f, 1e-6f);
  HS_EXPECT_NEAR(math::quintic_kernel(2.0f), 1.0f, 1e-6f);

  float prev = -1.0f;
  for (int i = 0; i <= 200; ++i) {
    float v = math::quintic_kernel(i / 200.0f);
    HS_EXPECT_TRUE(v >= prev);
    prev = v;
  }

  HS_EXPECT_NEAR(math::quintic_kernel(0.25f), 0.103515625f, 1e-7f);
  HS_EXPECT_NEAR(math::quintic_kernel(0.75f), 0.896484375f, 1e-7f);

  // Quintic endpoint increments are cubic in the step size.
  float dl = math::quintic_kernel(0.01f) - math::quintic_kernel(0.0f);
  float dr = math::quintic_kernel(1.0f) - math::quintic_kernel(0.99f);
  HS_EXPECT_TRUE(std::abs(dl) < 2e-5f);
  HS_EXPECT_TRUE(std::abs(dr) < 2e-5f);
}

// ============================================================================
// unit_cup / unit_bell
// ============================================================================

/**
 * @brief Verifies the unit cup and bell curves: endpoint and midpoint values,
 *        symmetry about 0.5, and bell as the complement of cup.
 */
inline void test_unit_cup_and_bell() {
  HS_EXPECT_EQ(math::unit_cup(0.0f), 1.0f);
  HS_EXPECT_EQ(math::unit_cup(0.25f), 0.5f);
  HS_EXPECT_EQ(math::unit_cup(0.5f), 0.0f);
  HS_EXPECT_EQ(math::unit_cup(0.75f), 0.5f);
  HS_EXPECT_EQ(math::unit_cup(1.0f), 1.0f);

  HS_EXPECT_EQ(math::unit_bell(0.0f), 0.0f);
  HS_EXPECT_EQ(math::unit_bell(0.25f), 0.5f);
  HS_EXPECT_EQ(math::unit_bell(0.5f), 1.0f);
  HS_EXPECT_EQ(math::unit_bell(0.75f), 0.5f);
  HS_EXPECT_EQ(math::unit_bell(1.0f), 0.0f);

  for (int i = 0; i <= 64; ++i) {
    const float t = static_cast<float>(i) / 64.0f;
    HS_EXPECT_EQ(math::unit_cup(t), math::unit_cup(1.0f - t));
    HS_EXPECT_NEAR(math::unit_cup(t) + math::unit_bell(t), 1.0f, 1e-7f);
  }
}

/** @brief Underpass opacity falls to zero along the gap's outer edge. */
inline void test_underpass_alpha_fades_edge_tail() {
  HS_EXPECT_NEAR(math::underpass_alpha(0.0f, 0.2f), 1.0f, 1e-6f);
  HS_EXPECT_NEAR(math::underpass_alpha(0.8f, 0.2f), 1.0f, 1e-6f);
  HS_EXPECT_NEAR(math::underpass_alpha(0.9f, 0.2f), 0.5f, 1e-6f);
  HS_EXPECT_NEAR(math::underpass_alpha(1.0f, 0.2f), 0.0f, 1e-6f);
}

// ============================================================================
// fast_atan2 / fast_acos / fast_sinf / fast_cosf
// ============================================================================

/**
 * @brief Verifies fast_atan2 at cardinal directions and across a full-circle
 *        sweep against std::atan2.
 */
inline void test_fast_atan2() {
  constexpr float ERROR_BOUND = 4e-3f;
  static_assert(ERROR_BOUND <= math::FAST_ATAN2_MAX_ERROR);
  HS_EXPECT_NEAR(math::fast_atan2(0.0f, 0.0f), math::PI_F * 0.5f, ERROR_BOUND);
  HS_EXPECT_NEAR(math::fast_atan2(-0.0f, -1.0f), math::PI_F, ERROR_BOUND);
  HS_EXPECT_NEAR(math::fast_atan2(0.0f, 1.0f), 0.0f, ERROR_BOUND);
  HS_EXPECT_NEAR(math::fast_atan2(1.0f, 0.0f), math::PI_F * 0.5f, ERROR_BOUND);
  HS_EXPECT_NEAR(math::fast_atan2(0.0f, -1.0f), math::PI_F, ERROR_BOUND);
  HS_EXPECT_NEAR(math::fast_atan2(-1.0f, 0.0f), -math::PI_F * 0.5f,
                 ERROR_BOUND);

  for (int i = 0; i < 64; ++i) {
    float a = -math::PI_F + (i * 2.0f * math::PI_F) / 64.0f;
    float y = std::sin(a);
    float x = std::cos(a);
    HS_EXPECT_NEAR(math::fast_atan2(y, x), std::atan2(y, x), ERROR_BOUND);
  }

  // Peak-error point, between the sweep's samples.
  {
    float a = -2.5702f, y = std::sin(a), x = std::cos(a);
    HS_EXPECT_NEAR(math::fast_atan2(y, x), std::atan2(y, x), ERROR_BOUND);
  }
}

/** @brief Azimuth is measured in signed half turns. */
inline void test_half_turns() {
  HS_EXPECT_EQ(math::half_turns(math::Vector(1, 0, 1)), 0.25f);
  HS_EXPECT_EQ(math::half_turns(math::Vector(-1, 0, 0)), 1.0f);
  HS_EXPECT_EQ(math::half_turns(math::Vector(0, 0, -1)), -0.5f);
}

/**
 * @brief Verifies diamond_angle's [0,4) range, cardinal anchors, scale
 *        invariance, and strict monotonicity with std::atan2.
 * @details The tiny-negative-y probes cover the fourth-quadrant seam, where
 *          4 + r rounds to exactly 4 and must fold to 0.
 */
inline void test_diamond_angle() {
  HS_EXPECT_NEAR(math::diamond_angle(0.0f, 1.0f), 0.0f, 1e-6f);
  HS_EXPECT_NEAR(math::diamond_angle(1.0f, 0.0f), 1.0f, 1e-6f);
  HS_EXPECT_NEAR(math::diamond_angle(0.0f, -1.0f), 2.0f, 1e-6f);
  HS_EXPECT_NEAR(math::diamond_angle(-1.0f, 0.0f), 3.0f, 1e-6f);

  // Degenerate origin.
  HS_EXPECT_NEAR(math::diamond_angle(0.0f, 0.0f), 0.0f, 1e-6f);

  // Scale invariance: only the direction matters.
  for (int i = 0; i < 32; ++i) {
    float a = (i * 2.0f * math::PI_F) / 32.0f;
    float y = std::sin(a), x = std::cos(a);
    HS_EXPECT_NEAR(math::diamond_angle(y * 1e4f, x * 1e4f),
                   math::diamond_angle(y, x), 1e-5f);
    HS_EXPECT_NEAR(math::diamond_angle(y * 1e-4f, x * 1e-4f),
                   math::diamond_angle(y, x), 1e-5f);
  }

  // Strictly increasing over one counter-clockwise turn, always in [0, 4).
  float prev = -1.0f;
  for (int i = 0; i < 1024; ++i) {
    float a = (i * 2.0f * math::PI_F) / 1024.0f;
    float d = math::diamond_angle(std::sin(a), std::cos(a));
    HS_EXPECT_TRUE(d >= 0.0f && d < 4.0f);
    HS_EXPECT_TRUE(d > prev);
    prev = d;
  }

  HS_EXPECT_EQ(math::diamond_angle<false>(-1e-9f, 1.0f), 4.0f);

  // Fourth-quadrant seam: y -> 0- with x > 0 must stay inside [0, 4).
  for (float y : {-1e-3f, -1e-6f, -1e-9f, -1e-12f, -1e-20f, -1e-30f}) {
    float d = math::diamond_angle(y, 1.0f);
    HS_EXPECT_TRUE(d >= 0.0f && d < 4.0f);
  }
}

/**
 * @brief Verifies fast_reciprocal across normal inputs and outputs at its
 * documented peak relative error.
 */
inline void test_fast_reciprocal() {
  HS_EXPECT_NEAR(math::fast_reciprocal(1.0f), 1.0f, 7e-6f);
  HS_EXPECT_NEAR(math::fast_reciprocal(4.0f), 0.25f, 7e-6f * 0.25f);
  HS_EXPECT_NEAR(math::fast_reciprocal(0.25f), 4.0f, 7e-6f * 4.0f);

  for (int exponent = -120; exponent <= 120; ++exponent) {
    for (int mantissa = 0; mantissa < 8; ++mantissa) {
      const float x = std::ldexp(1.0f + 0.125f * mantissa, exponent);
      const float reference = 1.0f / x;
      HS_EXPECT_LE(std::abs(math::fast_reciprocal(x) - reference) / reference,
                   7e-6f);
    }
  }
}

/** @brief Both reciprocal square root refinements stay low within rounding. */
inline void test_fast_rsqrt() {
  HS_EXPECT_NEAR(math::fast_rsqrt(1.0f), 1.0f, 5e-6f);
  HS_EXPECT_NEAR(math::fast_rsqrt(4.0f), 0.5f, 5e-6f * 0.5f);
  HS_EXPECT_NEAR(math::fast_rsqrt(0.25f), 2.0f, 5e-6f * 2.0f);

  // Both exponent parities across ~12 decades: the bit-hack seed's quality
  // alternates with the low exponent bit.
  for (int i = 0; i <= 512; ++i) {
    const float x = std::pow(10.0f, -6.0f + (12.0f * i) / 512.0f);
    const double ref = 1.0 / std::sqrt(static_cast<double>(x));
    const double error = (math::fast_rsqrt(x) - ref) / ref;
    const double one_step_error = (math::fast_rsqrt<1>(x) - ref) / ref;
    HS_EXPECT_LE(error, 5e-7);
    HS_EXPECT_GE(error, -5e-6);
    HS_EXPECT_LE(one_step_error, 5e-7);
    HS_EXPECT_GE(one_step_error, -1.8e-3);
  }
}

/** @brief The folded sine agrees with libm from zero through pi. */
inline void test_constexpr_sin() {
  for (int i = 0; i <= 512; ++i) {
    HS_CONTEXT("sample", i);
    const float x = math::PI_F * i / 512.0f;
    HS_EXPECT_NEAR(math::constexpr_sin(x), std::sin(static_cast<double>(x)),
                   5e-6);
  }
}

/** @brief The constexpr square root agrees with libm across radicand scales. */
inline void test_constexpr_sqrt() {
  for (int i = 1; i <= 80; ++i) {
    const float x = 0.05f * static_cast<float>(i);
    HS_EXPECT_NEAR(math::constexpr_sqrt(x), std::sqrt(static_cast<double>(x)),
                   1e-6);
  }
  for (int decade = -30; decade <= 22; decade += 4) {
    HS_CONTEXT("decade", decade);
    const float x = std::pow(10.0f, static_cast<float>(decade));
    HS_EXPECT_NEAR_REL(math::constexpr_sqrt(x),
                       std::sqrt(static_cast<double>(x)), 1e-6);
  }
  static_assert(math::constexpr_sqrt(400.0f) == 20.0f);
  static_assert(math::constexpr_sqrt(1.0e4f) == 100.0f);
  static_assert(math::constexpr_sqrt(0.0f) == 0.0f);
  static_assert(math::constexpr_sqrt(-1.0f) == 0.0f);
  HS_EXPECT_EQ(math::constexpr_sqrt(0.0f), 0.0f);
  HS_EXPECT_EQ(math::constexpr_sqrt(-1.0f), 0.0f);
}

/**
 * @brief Checks fast_acos's peak error, clamping and NaN result.
 */
inline void test_fast_acos() {
  static_assert(math::FAST_ACOS_PEAK_ERROR <= math::FAST_ACOS_MAX_ERROR);
  HS_EXPECT_NEAR(math::fast_acos(1.0f), 0.0f, 2e-4f);
  HS_EXPECT_NEAR(math::fast_acos(-1.0f), math::PI_F, 2e-4f);
  HS_EXPECT_NEAR(math::fast_acos(0.0f), math::PI_F * 0.5f, 2e-4f);

  HS_EXPECT_NEAR(math::fast_acos(1.5f), 0.0f, 2e-4f);
  HS_EXPECT_NEAR(math::fast_acos(-1.5f), math::PI_F, 2e-4f);
  HS_EXPECT_EQ(math::fast_acos(std::numeric_limits<float>::quiet_NaN()), 0.0f);

  double worst = 0.0;
  const auto record_error = [&worst](float x) {
    const double reference = std::acos(static_cast<double>(x));
    const double error = std::abs(math::fast_acos(x) - reference);
    worst = hs_test::fold_worst(worst, error);
  };
  for (int i = -32768; i <= 32768; ++i)
    record_error(static_cast<float>(i) / 32768.0f);
  record_error(std::nextafter(-1.0f, 0.0f));
  record_error(std::nextafter(1.0f, 0.0f));
  HS_EXPECT_LE(worst, math::FAST_ACOS_PEAK_ERROR);
  std::printf("  [fast_acos] worst error %.3g\n", worst);
}

/**
 * @brief Verifies precise_atan2 against std::atan2 around the full circle and
 *        at the axes, and returns 0 at the origin.
 */
inline void test_precise_atan2() {
  HS_EXPECT_EQ(math::precise_atan2(0.0f, 0.0f), 0.0f);
  float worst = 0.0f;
  for (int i = 0; i < 4096; ++i) {
    const double angle =
        -std::numbers::pi + i * (2.0 * std::numbers::pi / 4096.0);
    for (float radius : {1e-3f, 1.0f, 250.0f}) {
      const float x = static_cast<float>(std::cos(angle)) * radius;
      const float y = static_cast<float>(std::sin(angle)) * radius;
      float error = std::abs(math::precise_atan2(y, x) - std::atan2(y, x));
      // -pi and pi name the same direction.
      error = std::min(error, std::abs(error - 2.0f * math::PI_F));
      worst = hs_test::fold_worst(worst, error);
    }
  }
  HS_EXPECT_LT(worst, 2e-5f);
  HS_EXPECT_NEAR(math::precise_atan2(1.0f, 0.0f), math::PI_F * 0.5f, 1e-5f);
  HS_EXPECT_NEAR(math::precise_atan2(0.0f, -1.0f), math::PI_F, 1e-5f);
}

/**
 * @brief Verifies fast_cbrt anchors, the x<=0 -> 0 clamp, and the documented
 *        ~2.3e-5 peak relative error across the documented positive domain.
 */
inline void test_fast_cbrt() {
  HS_EXPECT_NEAR(math::fast_cbrt(-1.0f), 0.0f, 1e-7f);
  HS_EXPECT_NEAR(math::fast_cbrt(0.0f), 0.0f, 1e-7f);
  HS_EXPECT_NEAR(math::fast_cbrt(1.0f), 1.0f, 2.3e-5f);
  HS_EXPECT_NEAR(math::fast_cbrt(8.0f), 2.0f, 2.3e-5f * 2.0f);

  for (int i = 1; i <= 256; ++i) {
    float x = (8.0f * i) / 256.0f;
    float rel = std::abs(math::fast_cbrt(x) - std::cbrt(x)) / std::cbrt(x);
    HS_EXPECT_LE(rel, 2.3e-5f);
  }

  for (int exponent = -96; exponent <= 94; ++exponent) {
    for (const float mantissa : {1.0f, 1.25f, 1.5f}) {
      const float x = std::ldexp(mantissa, exponent);
      const float expected = std::cbrt(x);
      const float relative_error =
          std::abs(math::fast_cbrt(x) - expected) / expected;
      HS_EXPECT_LE(relative_error, 2.3e-5f);
    }
  }
  HS_EXPECT_EQ(math::fast_cbrt(1e-35f), 0.0f);
}

/**
 * @brief Verifies fast_cbrt3 tracks three separate fast_cbrt calls, clamps
 *        non-positive inputs, and stays accurate inside the documented
 *        window of the shared reciprocal.
 */
inline void test_fast_cbrt3() {
  for (int i = 0; i < 64; ++i) {
    float x[3], o[3];
    for (int j = 0; j < 3; ++j)
      x[j] = 1.0f + 65534.0f * ((i * 3 + j) % 61) / 60.0f;
    math::fast_cbrt3(x[0], x[1], x[2], o[0], o[1], o[2]);
    for (int j = 0; j < 3; ++j) {
      float ref = math::fast_cbrt(x[j]);
      HS_EXPECT_LE(std::abs(o[j] - ref) / ref, 1e-6f);
      float rel = std::abs(o[j] - std::cbrt(x[j])) / std::cbrt(x[j]);
      HS_EXPECT_LE(rel, 2.3e-5f);
    }
  }

  // Non-positive inputs clamp to 0 without poisoning the shared product.
  {
    float o[3];
    math::fast_cbrt3(-1.0f, 0.0f, 8.0f, o[0], o[1], o[2]);
    HS_EXPECT_NEAR(o[0], 0.0f, 1e-7f);
    HS_EXPECT_NEAR(o[1], 0.0f, 1e-7f);
    HS_EXPECT_NEAR(o[2], 2.0f, 2.3e-5f * 2.0f);
  }

  // Both window endpoints are within the scalar helper's accurate domain.
  for (float v : {1.0e11f, 1.0e-12f}) {
    float o[3];
    math::fast_cbrt3(v, v, v, o[0], o[1], o[2]);
    float ref = math::fast_cbrt(v);
    float exact = std::cbrt(v);
    for (int j = 0; j < 3; ++j) {
      HS_EXPECT_TRUE(std::isfinite(o[j]));
      HS_EXPECT_LE(std::abs(o[j] - ref) / ref, 1e-5f);
      HS_EXPECT_LE(std::abs(o[j] - exact) / exact, 2.3e-5f);
    }
  }
}

/**
 * @brief Verifies fast_cbrt6 tracks six separate fast_cbrt calls and holds the
 *        documented ~2.3e-5 error against cbrtf across its usable domain.
 * @details The shared reciprocal re-associates the arithmetic, so agreement
 *          with fast_cbrt is close rather than exact. Also pins the x<=0 -> 0
 *          clamp and accuracy below the numerator-overflow ceiling.
 */
inline void test_fast_cbrt6() {
  // Agreement with the scalar helper across the u16-magnitude LMS range.
  for (int i = 0; i < 64; ++i) {
    float x[6], o[6];
    for (int j = 0; j < 6; ++j)
      x[j] = 1.0f + 65534.0f * ((i * 6 + j) % 61) / 60.0f;
    math::fast_cbrt6(x, o);
    for (int j = 0; j < 6; ++j) {
      float ref = math::fast_cbrt(x[j]);
      HS_EXPECT_LE(std::abs(o[j] - ref) / ref, 1e-6f);
      float rel = std::abs(o[j] - std::cbrt(x[j])) / std::cbrt(x[j]);
      HS_EXPECT_LE(rel, 2.3e-5f);
    }
  }

  // Non-positive inputs clamp to 0 without poisoning the shared product.
  {
    const float X[6] = {-1.0f, 0.0f, -0.0f, 8.0f, 1.0f, 27.0f};
    float o[6];
    math::fast_cbrt6(X, o);
    HS_EXPECT_NEAR(o[0], 0.0f, 1e-7f);
    HS_EXPECT_NEAR(o[1], 0.0f, 1e-7f);
    HS_EXPECT_NEAR(o[2], 0.0f, 1e-7f);
    HS_EXPECT_NEAR(o[3], 2.0f, 2.3e-5f * 2.0f);
    HS_EXPECT_NEAR(o[4], 1.0f, 2.3e-5f);
    HS_EXPECT_NEAR(o[5], 3.0f, 2.3e-5f * 3.0f);
  }

  // Just under the documented overflow ceiling the result is still accurate.
  {
    const float V = 4.0e5f;
    const float X[6] = {V, V, V, V, V, V};
    float o[6];
    math::fast_cbrt6(X, o);
    for (int j = 0; j < 6; ++j) {
      HS_EXPECT_TRUE(std::isfinite(o[j]));
      float rel = std::abs(o[j] - std::cbrt(V)) / std::cbrt(V);
      HS_EXPECT_LE(rel, 2.3e-5f);
    }
  }
}

/**
 * @brief Verifies fast_expf anchors, the large-magnitude saturation to 0, and
 *        the documented full-function relative error over the x<=0 domain.
 */
inline void test_fast_expf() {
  HS_EXPECT_NEAR(math::fast_expf(0.0f), 1.0f, 1e-6f);
  HS_EXPECT_NEAR(math::fast_expf(-1.0f), std::exp(-1.0f), 5.2e-6f);
  HS_EXPECT_NEAR(math::fast_expf(-10.0f), std::exp(-10.0f),
                 5.2e-6f * std::exp(-10.0f));

  for (int i = 0; i <= 512; ++i) {
    float x = -30.0f + (30.0f * i) / 512.0f;
    float ref = std::exp(x);
    float rel = std::abs(math::fast_expf(x) - ref) / ref;
    HS_EXPECT_LE(rel, 5.2e-6f);
  }

  const float boundary = -std::log(2.0f);
  HS_EXPECT_NEAR(math::fast_expf(std::nextafter(boundary, -INFINITY)),
                 math::fast_expf(std::nextafter(boundary, INFINITY)), 2e-7f);

  HS_EXPECT_GT(math::fast_expf(-87.0f), 0.0f);
  HS_EXPECT_EQ(math::fast_expf(-88.0f), 0.0f);
  HS_EXPECT_EQ(math::fast_expf(-100.0f), 0.0f);
  HS_EXPECT_EQ(math::fast_expf(-200.0f), 0.0f);
}

/**
 * @brief Verifies fast_sinf/fast_cosf at key angles, the Pythagorean identity,
 *        and periodicity.
 * @details The periodicity check exercises range reduction beyond ±2π.
 */
inline void test_fast_sinf_cosf() {
  HS_EXPECT_NEAR(math::fast_sinf(0.0f), 0.0f, 1.7e-3f);
  HS_EXPECT_NEAR(math::fast_sinf(math::PI_F * 0.5f), 1.0f, 1.7e-3f);
  HS_EXPECT_NEAR(math::fast_sinf(math::PI_F), 0.0f, 1.7e-3f);
  HS_EXPECT_NEAR(math::fast_sinf(-math::PI_F * 0.5f), -1.0f, 1.7e-3f);

  HS_EXPECT_NEAR(math::fast_cosf(0.0f), 1.0f, 1.7e-3f);
  HS_EXPECT_NEAR(math::fast_cosf(math::PI_F * 0.5f), 0.0f, 1.7e-3f);
  HS_EXPECT_NEAR(math::fast_cosf(math::PI_F), -1.0f, 1.7e-3f);

  for (int i = 0; i <= 256; ++i) {
    float a = -3.0f * math::PI_F + (i * 6.0f * math::PI_F) / 256.0f;
    HS_EXPECT_NEAR(math::fast_sinf(a), std::sin(a), 1.7e-3f);
    HS_EXPECT_NEAR(math::fast_cosf(a), std::cos(a), 1.7e-3f);
  }

  for (int i = 0; i < 32; ++i) {
    float a = -3.0f * math::PI_F + (i * 6.0f * math::PI_F) / 32.0f;
    float s = math::fast_sinf(a);
    float c = math::fast_cosf(a);
    HS_EXPECT_NEAR(s * s + c * c, 1.0f, 5e-3f);
  }

  for (int i = 0; i < 16; ++i) {
    float a = i * 0.3f;
    HS_EXPECT_NEAR(math::fast_sinf(a + 2.0f * math::PI_F), math::fast_sinf(a),
                   3e-3f);
    HS_EXPECT_NEAR(math::fast_sinf(a - 2.0f * math::PI_F), math::fast_sinf(a),
                   3e-3f);
  }
}

/**
 * @brief Verifies fast_sincosf_0_pi reproduces fast_sinf/fast_cosf bit for bit
 *        across its documented [0, pi] domain.
 */
inline void test_fast_sincosf_0_pi() {
  float first_bad = -1.0f;
  int divergent = 0;
  int probed = 0;
  auto check = [&](float ang) {
    float s, c;
    math::fast_sincosf_0_pi(ang, s, c);
    ++probed;
    if (std::bit_cast<uint32_t>(s) !=
            std::bit_cast<uint32_t>(math::fast_sinf(ang)) ||
        std::bit_cast<uint32_t>(c) !=
            std::bit_cast<uint32_t>(math::fast_cosf(ang))) {
      if (divergent == 0)
        first_bad = ang;
      ++divergent;
    }
  };

  const uint32_t pi_bits = std::bit_cast<uint32_t>(math::PI_F);
  const uint32_t half_pi_bits = std::bit_cast<uint32_t>(math::PI_F * 0.5f);
  constexpr uint32_t BOUNDARY_ULPS = 65536;
  for (uint32_t bits = 0; bits <= BOUNDARY_ULPS; ++bits)
    check(std::bit_cast<float>(bits));
  for (uint32_t center : {half_pi_bits, pi_bits}) {
    for (uint32_t bits = center - BOUNDARY_ULPS;
         bits <= center + BOUNDARY_ULPS && bits <= pi_bits; ++bits)
      check(std::bit_cast<float>(bits));
  }
  constexpr uint32_t STRIDE = 4093;
  for (uint64_t bits = 0; bits <= pi_bits; bits += STRIDE)
    check(std::bit_cast<float>(static_cast<uint32_t>(bits)));
  check(math::PI_F);

  HS_EXPECT_EQ(divergent, 0);
  HS_EXPECT_EQ(first_bad, -1.0f);
  HS_EXPECT_GT(probed, 500000);

  for (int i = 0; i <= 256; ++i) {
    float x = (i * math::PI_F) / 256.0f;
    float s, c;
    math::fast_sincosf_0_pi(x, s, c);
    HS_EXPECT_NEAR(s, std::sin(x), 1.8e-3f);
    HS_EXPECT_NEAR(c, std::cos(x), 1.8e-3f);
    HS_EXPECT_NEAR(s * s + c * c, 1.0f, 5e-3f);
  }
}

/** @brief Verifies poly_sincosf_0_pi's absolute error across [0, pi]. */
inline void test_poly_sincosf_0_pi() {
  double worst = 0.0;
  for (int i = 0; i <= 65536; ++i) {
    const float x = (float(i) * math::PI_F) / 65536.0f;
    float s, c;
    math::poly_sincosf_0_pi(x, s, c);
    const double sine_error = std::fabs(double(s) - std::sin(double(x)));
    const double cosine_error = std::fabs(double(c) - std::cos(double(x)));
    worst = std::max(worst, std::max(sine_error, cosine_error));
    HS_EXPECT_LE(sine_error, 3e-7);
    HS_EXPECT_LE(cosine_error, 3e-7);
  }
  std::printf("  [poly_sincosf_0_pi] worst error %.3g\n", worst);
}

// ============================================================================
// Vector — construction
// ============================================================================

/**
 * @brief Verifies Vector constructors (default-zero, null-tag zero, component, copy)
 *        and assignment.
 */
inline void test_vector_construction() {
  math::Vector v0;
  HS_EXPECT_NEAR(v0.x, 0.0f, 1e-7f);
  HS_EXPECT_NEAR(v0.y, 0.0f, 1e-7f);
  HS_EXPECT_NEAR(v0.z, 0.0f, 1e-7f);

  math::Vector v_null_tag(0);
  HS_EXPECT_VEC(v_null_tag, math::Vector(0, 0, 0), 1e-7f);

  math::Vector v(1.0f, 2.0f, 3.0f);
  HS_EXPECT_NEAR(v.x, 1.0f, 0.0f);
  HS_EXPECT_NEAR(v.y, 2.0f, 0.0f);
  HS_EXPECT_NEAR(v.z, 3.0f, 0.0f);

  math::Vector vc(v);
  HS_EXPECT_VEC(vc, v, 0.0f);

  math::Vector vassigned;
  vassigned = v;
  HS_EXPECT_VEC(vassigned, v, 0.0f);
}

/**
 * @brief Verifies Vector::from_spherical axis mappings, poles, and unit-length
 *        preservation.
 */
inline void test_vector_spherical_construction() {
  // theta=0, phi=π/2 → +X axis
  HS_EXPECT_VEC(math::Vector::from_spherical(0.0f, math::PI_F * 0.5f),
                math::Vector(1, 0, 0), 1e-6f);
  // theta=π/2, phi=π/2 → +Z axis
  HS_EXPECT_VEC(
      math::Vector::from_spherical(math::PI_F * 0.5f, math::PI_F * 0.5f),
      math::Vector(0, 0, 1), 1e-6f);
  // phi=0 → +Y (north pole)
  HS_EXPECT_VEC(math::Vector::from_spherical(0.0f, 0.0f), math::Vector(0, 1, 0),
                1e-6f);
  // phi=π → -Y (south pole)
  HS_EXPECT_VEC(math::Vector::from_spherical(0.0f, math::PI_F),
                math::Vector(0, -1, 0), 1e-6f);

  math::Vector u = math::Vector::from_spherical(0.8f, 1.1f);
  HS_EXPECT_NEAR(u.length(), 1.0f, 1e-6f);
  const double THETA = static_cast<double>(0.8f);
  const double PHI = static_cast<double>(1.1f);
  HS_EXPECT_NEAR(u.x, std::sin(PHI) * std::cos(THETA), 1e-6);
  HS_EXPECT_NEAR(u.y, std::cos(PHI), 1e-6);
  HS_EXPECT_NEAR(u.z, std::sin(PHI) * std::sin(THETA), 1e-6);
}

/**
 * @brief Verifies Vector ==/!= tolerant comparison (equal within TOLERANCE,
 *        unequal beyond).
 */
inline void test_vector_equality() {
  math::Vector a(1, 2, 3), b(1, 2, 3);
  HS_EXPECT_EQ(a, b);
  HS_EXPECT_FALSE(a != b);
  for (float *component : {&b.x, &b.y, &b.z}) {
    for (float delta : {-0.001f, 0.001f}) {
      b = a;
      *component += delta;
      HS_EXPECT_FALSE(a == b);
      HS_EXPECT_TRUE(a != b);
    }
  }

  HS_EXPECT_EQ(math::Vector(1, 0, 0), math::Vector(1.00005f, 0, 0));
  HS_EXPECT_FALSE(math::Vector(1, 0, 0) == math::Vector(1.001f, 0, 0));
}

// ============================================================================
// Vector — arithmetic
// ============================================================================

/**
 * @brief Verifies Vector +, -, negate, scalar * and / (both orders), and
 *        compound assignment.
 */
inline void test_vector_arithmetic() {
  math::Vector a(1, 2, 3), b(4, 5, 6);
  HS_EXPECT_VEC(a + b, math::Vector(5, 7, 9), 1e-6f);
  HS_EXPECT_VEC(b - a, math::Vector(3, 3, 3), 1e-6f);
  HS_EXPECT_VEC(-a, math::Vector(-1, -2, -3), 1e-6f);
  HS_EXPECT_VEC(a * 2.0f, math::Vector(2, 4, 6), 1e-6f);
  HS_EXPECT_VEC(2.0f * a, math::Vector(2, 4, 6), 1e-6f);
  HS_EXPECT_VEC(a / 2.0f, math::Vector(0.5f, 1.0f, 1.5f), 1e-6f);

  math::Vector c(1, 2, 3);
  c += b;
  HS_EXPECT_VEC(c, math::Vector(5, 7, 9), 1e-6f);
  c -= b;
  HS_EXPECT_VEC(c, math::Vector(1, 2, 3), 1e-6f);
  c *= 3.0f;
  HS_EXPECT_VEC(c, math::Vector(3, 6, 9), 1e-6f);
  c /= 3.0f;
  HS_EXPECT_VEC(c, math::Vector(1, 2, 3), 1e-6f);
}

/**
 * @brief Verifies Vector length()/magnitude() Euclidean norm.
 */
inline void test_vector_length() {
  HS_EXPECT_NEAR(math::Vector(3, 4, 0).length(), 5.0f, 1e-6f);
  HS_EXPECT_NEAR(math::Vector(0, 0, 0).length(), 0.0f, 1e-7f);
  HS_EXPECT_NEAR(math::Vector(1, 2, 2).magnitude(), 3.0f, 1e-6f);
}

/**
 * @brief Verifies Vector normalize()/normalized() and the normalized_or()
 *        fallback.
 */
inline void test_vector_normalize() {
  math::Vector v(3, 0, 4);
  v.normalize();
  HS_EXPECT_NEAR(v.length(), 1.0f, 1e-6f);
  HS_EXPECT_VEC(v, math::Vector(0.6f, 0.0f, 0.8f), 1e-6f);

  math::Vector u(0, 5, 0);
  math::Vector n = u.normalized();
  HS_EXPECT_VEC(u, math::Vector(0, 5, 0), 1e-6f);
  HS_EXPECT_VEC(n, math::Vector(0, 1, 0), 1e-6f);

  // normalized_or() returns the fallback for a zero-length input (which traps
  // under strict normalize()), else normalizes as usual.
  HS_EXPECT_VEC(
      math::normalized_or(math::Vector(0, 0, 0), math::Vector(1, 0, 0)),
      math::Vector(1, 0, 0), 1e-6f);
  HS_EXPECT_VEC(
      math::normalized_or(math::Vector(0, 6, 0), math::Vector(1, 0, 0)),
      math::Vector(0, 1, 0), 1e-6f);
}

// ============================================================================
// Snorm3
// ============================================================================

/**
 * @brief Pins Snorm3's sampled round-trip accuracy with quantization-plus-rounding
 *        component and chord tolerances, endpoint codes exact, and
 *        out-of-domain components saturated rather than wrapped.
 */
inline void test_snorm3_roundtrip_bound() {
  constexpr float COMPONENT_BOUND = SNORM3_COMPONENT_BOUND;
  constexpr float CHORD_BOUND = 2.65e-5f;

  const math::Snorm3 endpoints = math::Snorm3::encode(math::Vector(1, 0, -1));
  HS_EXPECT_EQ(endpoints.x, 32767);
  HS_EXPECT_EQ(endpoints.y, 0);
  HS_EXPECT_EQ(endpoints.z, -32767);
  HS_EXPECT_VEC(endpoints.decode(), math::Vector(1, 0, -1), COMPONENT_BOUND);

  const math::Snorm3 saturated =
      math::Snorm3::encode(math::Vector(4.0f, -9.0f, 1.0f + 1e-3f));
  HS_EXPECT_EQ(saturated.x, 32767);
  HS_EXPECT_EQ(saturated.y, -32767);
  HS_EXPECT_EQ(saturated.z, 32767);

  hs::Pcg32 rng(20260803u);
  for (int i = 0; i < 256; ++i) {
    const math::Vector v =
        math::normalized_or(rand_cube_vector(rng), math::Vector(1, 0, 0));
    const math::Vector decoded = math::Snorm3::encode(v).decode();
    HS_EXPECT_LE(std::abs(decoded.x - v.x), COMPONENT_BOUND);
    HS_EXPECT_LE(std::abs(decoded.y - v.y), COMPONENT_BOUND);
    HS_EXPECT_LE(std::abs(decoded.z - v.z), COMPONENT_BOUND);
    HS_EXPECT_LE(math::distance_between(decoded, v), CHORD_BOUND);
    // Near-unit, not unit: callers that need exact length must renormalize.
    HS_EXPECT_NEAR(decoded.length(), 1.0f, CHORD_BOUND);
  }
}

// ============================================================================
// Vector — free functions (dot, cross, distance, angle_between)
// ============================================================================

/**
 * @brief Verifies dot and cross: orthogonality, the right-handed basis,
 *        anticommutativity, and that a×b is perpendicular to both operands.
 */
inline void test_dot_cross() {
  math::Vector x(1, 0, 0), y(0, 1, 0), z(0, 0, 1);

  HS_EXPECT_NEAR(math::dot(x, y), 0.0f, 1e-6f);
  HS_EXPECT_NEAR(math::dot(x, x), 1.0f, 1e-6f);
  HS_EXPECT_NEAR(math::dot(x, -x), -1.0f, 1e-6f);
  HS_EXPECT_NEAR(math::dot(math::Vector(1, 2, 3), math::Vector(4, -5, 6)),
                 4 - 10 + 18, 1e-5f);

  HS_EXPECT_VEC(math::cross(x, y), z, 1e-6f);
  HS_EXPECT_VEC(math::cross(y, z), x, 1e-6f);
  HS_EXPECT_VEC(math::cross(z, x), y, 1e-6f);
  HS_EXPECT_VEC(math::cross(y, x), -z, 1e-6f);
  HS_EXPECT_VEC(math::cross(math::Vector(2, 3, 5), math::Vector(2, 3, 5)),
                math::Vector(0, 0, 0), 1e-6f);
  // a × b is perpendicular to both operands.
  math::Vector a(1, 2, 3), b(4, -5, 6);
  math::Vector c = math::cross(a, b);
  HS_EXPECT_NEAR(math::dot(c, a), 0.0f, 1e-4f);
  HS_EXPECT_NEAR(math::dot(c, b), 0.0f, 1e-4f);
}

/**
 * @brief Verifies distance_between/distance_squared, including the
 *        coincident-point zero.
 */
inline void test_distance() {
  math::Vector a(1, 2, 3), b(4, 6, 3);
  HS_EXPECT_NEAR(math::distance_between(a, b), 5.0f, 1e-6f);
  HS_EXPECT_NEAR(math::distance_squared(a, b), 25.0f, 1e-5f);
  HS_EXPECT_NEAR(math::distance_between(a, a), 0.0f, 1e-6f);
  HS_EXPECT_NEAR(math::distance_squared(a, a), 0.0f, 1e-6f);
}

/**
 * @brief Verifies angle_between for vectors: cardinal angles and
 *        magnitude-independence.
 */
inline void test_angle_between_vectors() {
  math::Vector x(1, 0, 0), y(0, 1, 0);
  HS_EXPECT_NEAR(math::angle_between(x, y), math::PI_F * 0.5f, 1e-3f);
  HS_EXPECT_NEAR(math::angle_between(x, x), 0.0f, 1e-3f);
  HS_EXPECT_NEAR(math::angle_between(x, -x), math::PI_F, 1e-3f);
  // Independent of operand magnitude.
  const math::Vector DIAGONAL(1.0f, 1.0f, 0.0f);
  HS_EXPECT_NEAR(math::angle_between(x * 5.0f, DIAGONAL * 0.3f),
                 math::PI_F * 0.25f, 1e-3f);
  HS_EXPECT_NEAR(math::angle_between(x * 0.3f, DIAGONAL * 5.0f),
                 math::PI_F * 0.25f, 1e-3f);
  HS_EXPECT_NEAR(math::angle_between(x * 5.0f, y * 0.3f), math::PI_F * 0.5f,
                 1e-3f);
  HS_EXPECT_NEAR(math::angle_between(x * 1e10f, x * 1e10f), 0.0f, 1e-3f);
  HS_EXPECT_NEAR(math::angle_between(x * 1e30f, DIAGONAL * 1e25f),
                 math::PI_F * 0.25f, 1e-3f);
}

// ============================================================================
// Spherical
// ============================================================================

/**
 * @brief Verifies Spherical accessors and Vector<->Spherical roundtrips (on-
 *        and off-equator).
 */
inline void test_spherical() {
  math::Spherical s(0.5f, 1.2f);
  HS_EXPECT_NEAR(s.theta, 0.5f, 1e-6f);
  HS_EXPECT_NEAR(s.phi, 1.2f, 1e-6f);

  math::Vector v_orig(0.6f, 0.0f, 0.8f);
  math::Spherical s2(v_orig);
  math::Vector v2(s2);
  HS_EXPECT_VEC(v2, v_orig, 5e-3f);

  math::Vector v3 = math::Vector(1.0f, 1.0f, 1.0f).normalized();
  math::Spherical s3(v3);
  math::Vector v3_back(s3);
  HS_EXPECT_VEC(v3_back, v3, 5e-3f);
}

// ============================================================================
// Quaternion
// ============================================================================

/**
 * @brief Verifies Quaternion constructors (identity default, scalar+components,
 *        scalar+Vector, copy) and assignment.
 */
inline void test_quaternion_construction() {
  math::Quaternion id;
  HS_EXPECT_NEAR(id.r, 1.0f, 1e-7f);
  HS_EXPECT_VEC(id.v, math::Vector(0, 0, 0), 1e-7f);

  math::Quaternion q(0.5f, 0.5f, 0.5f, 0.5f);
  HS_EXPECT_NEAR(q.r, 0.5f, 0.0f);
  HS_EXPECT_VEC(q.v, math::Vector(0.5f, 0.5f, 0.5f), 0.0f);

  math::Quaternion qv(0.7f, math::Vector(0.1f, 0.2f, 0.3f));
  HS_EXPECT_NEAR(qv.r, 0.7f, 0.0f);
  HS_EXPECT_VEC(qv.v, math::Vector(0.1f, 0.2f, 0.3f), 0.0f);

  math::Quaternion qc(q);
  HS_EXPECT_QUAT(qc, q, 1e-7f);

  math::Quaternion qa;
  qa = q;
  HS_EXPECT_QUAT(qa, q, 1e-7f);
}

/**
 * @brief Verifies Quaternion +, -, scalar * and /, negate, and componentwise
 *        compound assignment.
 */
inline void test_quaternion_arithmetic() {
  math::Quaternion a(1, 2, 3, 4), b(0.5f, 1, 1.5f, 2);
  HS_EXPECT_QUAT(a + b, math::Quaternion(1.5f, 3, 4.5f, 6), 1e-6f);
  HS_EXPECT_QUAT(a - b, math::Quaternion(0.5f, 1, 1.5f, 2), 1e-6f);
  HS_EXPECT_QUAT(a * 2.0f, math::Quaternion(2, 4, 6, 8), 1e-6f);
  HS_EXPECT_QUAT(2.0f * a, math::Quaternion(2, 4, 6, 8), 1e-6f);
  HS_EXPECT_QUAT(a / 2.0f, math::Quaternion(0.5f, 1, 1.5f, 2), 1e-6f);
  HS_EXPECT_QUAT(-a, math::Quaternion(-1, -2, -3, -4), 1e-6f);

  math::Quaternion c(1, 2, 3, 4);
  c += b;
  HS_EXPECT_QUAT(c, math::Quaternion(1.5f, 3, 4.5f, 6), 1e-6f);
  c -= b;
  HS_EXPECT_QUAT(c, math::Quaternion(1, 2, 3, 4), 1e-6f);
  c *= 0.5f;
  HS_EXPECT_QUAT(c, math::Quaternion(0.5f, 1, 1.5f, 2), 1e-6f);
}

/**
 * @brief Verifies Quaternion squared_magnitude()/magnitude().
 */
inline void test_quaternion_magnitude() {
  math::Quaternion q(0.5f, 0.5f, 0.5f, 0.5f);
  HS_EXPECT_NEAR(q.squared_magnitude(), 1.0f, 1e-6f);
  HS_EXPECT_NEAR(q.magnitude(), 1.0f, 1e-6f);

  math::Quaternion p(1, 2, 2, 0);
  HS_EXPECT_NEAR(p.squared_magnitude(), 9.0f, 1e-5f);
  HS_EXPECT_NEAR(p.magnitude(), 3.0f, 1e-6f);
}

/**
 * @brief Verifies conjugate() and inverse().
 * @details For a unit q the two coincide; q*q^-1 = identity holds for unit
 *          and non-unit quaternions alike.
 */
inline void test_quaternion_conjugate_inverse() {
  math::Quaternion q(0.5f, 0.5f, 0.5f, 0.5f); // unit
  math::Quaternion conj = q.conjugate();
  HS_EXPECT_QUAT(conj, math::Quaternion(0.5f, -0.5f, -0.5f, -0.5f), 1e-6f);

  HS_EXPECT_QUAT(q.inverse(), conj, 1e-6f);

  HS_EXPECT_QUAT(q * q.inverse(), math::Quaternion(1, 0, 0, 0), 1e-6f);

  // inverse() inverts a non-unit quaternion too.
  math::Quaternion p(2, -3, 4, -1);
  HS_EXPECT_QUAT(p * p.inverse(), math::Quaternion(1, 0, 0, 0), 1e-6f);
}

/**
 * @brief Verifies Quaternion normalize() (in place) and normalized()
 *        (non-mutating).
 */
inline void test_quaternion_normalize() {
  math::Quaternion p(1, 2, -2, 4);
  p.normalize();
  HS_EXPECT_NEAR(p.magnitude(), 1.0f, 1e-6f);
  HS_EXPECT_QUAT(p, math::Quaternion(0.2f, 0.4f, -0.4f, 0.8f), 1e-6f);

  math::Quaternion u(3, 6, -6, 12);
  math::Quaternion n = u.normalized();
  HS_EXPECT_QUAT(u, math::Quaternion(3, 6, -6, 12), 1e-6f);
  HS_EXPECT_QUAT(n, math::Quaternion(0.2f, 0.4f, -0.4f, 0.8f), 1e-6f);
}

/**
 * @brief Verifies the Hamilton product: identity laws, basis relations
 *        (i²=j²=k²=ijk=-1, cyclic products), non-commutativity, and *=
 *        consistency.
 */
inline void test_quaternion_multiplication() {
  math::Quaternion id;
  math::Quaternion q(0.5f, 0.5f, 0.5f, 0.5f);

  HS_EXPECT_QUAT(id * q, q, 1e-6f);
  HS_EXPECT_QUAT(q * id, q, 1e-6f);

  // Hamilton basis: i² = j² = k² = ijk = -1
  math::Quaternion i(0, 1, 0, 0), j(0, 0, 1, 0), k(0, 0, 0, 1);
  math::Quaternion neg_one(-1, 0, 0, 0);
  HS_EXPECT_QUAT(i * i, neg_one, 1e-6f);
  HS_EXPECT_QUAT(j * j, neg_one, 1e-6f);
  HS_EXPECT_QUAT(k * k, neg_one, 1e-6f);
  HS_EXPECT_QUAT(i * j * k, neg_one, 1e-6f);

  HS_EXPECT_QUAT(i * j, k, 1e-6f);
  HS_EXPECT_QUAT(j * k, i, 1e-6f);
  HS_EXPECT_QUAT(k * i, j, 1e-6f);
  HS_EXPECT_QUAT(j * i, -k, 1e-6f);

  math::Quaternion product(i);
  product *= j;
  HS_EXPECT_QUAT(product, k, 1e-6f);

  math::Quaternion qa(0.5f, 0.5f, 0.5f, 0.5f), qb(qa);
  qa *= qa;
  HS_EXPECT_QUAT(qa, qb * qb, 1e-6f);
}

/**
 * @brief Quaternion equality compares every component within tolerance.
 */
inline void test_quaternion_equality() {
  math::Quaternion a(1, 2, 3, 4), b(1, 2, 3, 4);
  HS_EXPECT_EQ(a, b);
  HS_EXPECT_FALSE(a != b);
  for (float *component : {&b.r, &b.v.x, &b.v.y, &b.v.z}) {
    for (float delta : {-0.001f, 0.001f}) {
      b = a;
      *component += delta;
      HS_EXPECT_FALSE(a == b);
      HS_EXPECT_TRUE(a != b);
    }
  }
  math::Quaternion d(1.00001f, 2, 3, 4); // within TOLERANCE
  HS_EXPECT_EQ(a, d);
}

/**
 * @brief Verifies the 4-component dot product on quaternions; self-dot equals
 *        squared magnitude.
 */
inline void test_dot_quaternion() {
  math::Quaternion a(1, 2, 3, 4), b(2, 3, 4, 5);
  HS_EXPECT_NEAR(math::dot(a, b), 1 * 2 + 2 * 3 + 3 * 4 + 4 * 5, 1e-5f);
  HS_EXPECT_NEAR(math::dot(a, a), a.squared_magnitude(), 1e-5f);
}

// ============================================================================
// make_rotation / rotate
// ============================================================================

/**
 * @brief Verifies make_rotation(axis, angle): identity at angle 0, unit-length
 *        result, and correct right-handed rotation of test vectors.
 */
inline void test_make_rotation_axis_angle() {
  math::Quaternion id = math::make_rotation(math::Vector(0, 1, 0), 0.0f);
  HS_EXPECT_NEAR(std::abs(id.r), 1.0f, 1e-5f);
  HS_EXPECT_VEC(id.v, math::Vector(0, 0, 0), 1e-5f);

  math::Quaternion qy90 =
      math::make_rotation(math::Vector(0, 1, 0), math::PI_F * 0.5f);
  HS_EXPECT_NEAR(qy90.magnitude(), 1.0f, 2e-6f);

  // 90° around +Y rotates (1,0,0) to (0,0,-1) [right-handed]
  HS_EXPECT_VEC(math::rotate(math::Vector(1, 0, 0), qy90),
                math::Vector(0, 0, -1), 1e-5f);

  // 180° around +Z rotates (1,0,0) to (-1,0,0)
  math::Quaternion qz180 =
      math::make_rotation(math::Vector(0, 0, 1), math::PI_F);
  HS_EXPECT_VEC(math::rotate(math::Vector(1, 0, 0), qz180),
                math::Vector(-1, 0, 0), 1e-5f);
  for (float angle : {0.3f, 1.234f, 2.1f}) {
    const auto rotation = math::make_rotation(math::Z_AXIS, angle);
    HS_EXPECT_VEC(math::rotate(math::X_AXIS, rotation),
                  math::Vector(cosf(angle), sinf(angle), 0.0f), 1e-5f);
  }
}

/**
 * @brief Verifies least_parallel_axis picks +Y only near +/-X, is scale
 *        invariant, and always seeds a well-conditioned cross, and that
 *        perpendicular_axis turns that seed into a unit tangent.
 */
inline void test_least_parallel_axis() {
  HS_EXPECT_VEC(math::least_parallel_axis(math::Vector(1, 0, 0)),
                math::Vector(0, 1, 0), 1e-6f);
  HS_EXPECT_VEC(math::least_parallel_axis(math::Vector(-1, 0, 0)),
                math::Vector(0, 1, 0), 1e-6f);
  HS_EXPECT_VEC(math::least_parallel_axis(math::Vector(0, 1, 0)),
                math::Vector(1, 0, 0), 1e-6f);
  HS_EXPECT_VEC(math::least_parallel_axis(math::Vector(0, 0, 1)),
                math::Vector(1, 0, 0), 1e-6f);

  for (float scale : {0x1p70f, 0x1p-80f}) {
    for (auto v : {math::X_AXIS, math::Y_AXIS, math::Vector(1, 0.5f, 0)}) {
      HS_EXPECT_VEC(math::least_parallel_axis(v * scale),
                    math::least_parallel_axis(v), 1e-6f);
    }
  }

  // Scale invariant: the cosine test is against |v|^2, not the raw component.
  HS_EXPECT_VEC(math::least_parallel_axis(math::Vector(50, 0, 0)),
                math::Vector(0, 1, 0), 1e-6f);
  HS_EXPECT_VEC(math::least_parallel_axis(math::Vector(0, 50, 0)),
                math::Vector(1, 0, 0), 1e-6f);

  for (float x :
       {std::nextafter(math::COS_AXIS_PARALLEL, 0.0f), math::COS_AXIS_PARALLEL,
        std::nextafter(math::COS_AXIS_PARALLEL, 1.0f)}) {
    for (float sign : {-1.0f, 1.0f}) {
      const math::Vector v(sign * x, std::sqrt(1.0f - x * x), 0.0f);
      const math::Vector c = math::cross(math::least_parallel_axis(v), v);
      HS_EXPECT_TRUE(math::dot(c, c) >= 1e-4f);
    }
  }

  for (int i = 0; i <= 128; ++i) {
    for (int j = 0; j <= 128; ++j) {
      float phi = (i * math::PI_F) / 128.0f;
      float theta = (j * 2.0f * math::PI_F) / 128.0f;
      math::Vector v(std::sin(phi) * std::cos(theta), std::cos(phi),
                     std::sin(phi) * std::sin(theta));
      math::Vector c = math::cross(math::least_parallel_axis(v), v);
      HS_EXPECT_TRUE(math::dot(c, c) >= 1e-4f);
      math::Vector t = math::perpendicular_axis(v);
      HS_EXPECT_NEAR(math::dot(t, t), 1.0f, 1e-5f);
      HS_EXPECT_NEAR(math::dot(t, v), 0.0f, 1e-6f);
    }
  }
}

/**
 * @brief Verifies make_rotation(from, to): parallel (identity), perpendicular,
 *        the antiparallel degenerate case (180°), and a generic
 *        direction-to-direction rotation.
 */
inline void test_make_rotation_from_to() {
  // Parallel → identity
  math::Quaternion id =
      math::make_rotation(math::Vector(1, 0, 0), math::Vector(1, 0, 0));
  HS_EXPECT_QUAT(id, math::Quaternion(1, 0, 0, 0), 1e-5f);

  math::Quaternion q =
      math::make_rotation(math::Vector(1, 0, 0), math::Vector(0, 1, 0));
  HS_EXPECT_VEC(math::rotate(math::Vector(1, 0, 0), q), math::Vector(0, 1, 0),
                1e-5f);

  // Antiparallel (degenerate): x to -x → 180° rotation.
  math::Quaternion qa =
      math::make_rotation(math::Vector(1, 0, 0), math::Vector(-1, 0, 0));
  HS_EXPECT_VEC(math::rotate(math::Vector(1, 0, 0), qa), math::Vector(-1, 0, 0),
                1e-5f);

  // Off-axis antipodes, whose float dot need not be exactly -1.
  const float crossover = std::sqrt(math::EPS_ANTIPARALLEL_SQ);
  for (const math::Vector &raw :
       {math::Vector(1, 1, 0), math::Vector(1, 1, 1), math::Vector(1, 2, 3),
        math::Vector(0.3f, -0.7f, 0.2f), math::Vector(-0.9f, 0.1f, 0.4f),
        math::Vector(0.05f, 0.99f, -0.13f)}) {
    const math::Vector v = raw.normalized();
    HS_EXPECT_VEC(math::rotate(v, math::make_rotation(v, -v)), -v, 1e-5f);
    const math::Vector side =
        math::cross(v, math::Vector(0, 0, 1)).normalized();
    for (float scale : {0.5f, 4.0f}) {
      const math::Vector near =
          math::rotate(-v, math::make_rotation(side, scale * crossover))
              .normalized();
      HS_EXPECT_VEC(math::rotate(v, math::make_rotation(v, near)), near, 1e-3f);
    }
  }

  math::Vector from(1, 1, 0);
  from.normalize();
  math::Vector to(0, 1, 1);
  to.normalize();
  math::Quaternion qg = math::make_rotation(from, to);
  HS_EXPECT_VEC(math::rotate(from, qg), to, 1e-5f);
  HS_EXPECT_NEAR(qg.magnitude(), 1.0f, 2e-6f);
}

/**
 * @brief Verifies quaternion_from_basis recovers the rotation whose columns are
 *        the given orthonormal axes, for an identity frame and a generic one.
 * @details Also covers the trace<=0 branch (a 180° frame).
 */
inline void test_quaternion_from_basis() {
  math::Quaternion id = math::quaternion_from_basis(
      math::Vector(1, 0, 0), math::Vector(0, 1, 0), math::Vector(0, 0, 1));
  HS_EXPECT_VEC(math::rotate(math::Vector(1, 0, 0), id), math::Vector(1, 0, 0),
                1e-5f);
  HS_EXPECT_VEC(math::rotate(math::Vector(0, 0, 1), id), math::Vector(0, 0, 1),
                1e-5f);

  math::Quaternion q0 =
      math::make_rotation(math::Vector(0.3f, 0.5f, 0.8f).normalized(), 1.1f);
  math::Vector cx = math::rotate(math::Vector(1, 0, 0), q0);
  math::Vector cy = math::rotate(math::Vector(0, 1, 0), q0);
  math::Vector cz = math::rotate(math::Vector(0, 0, 1), q0);
  math::Quaternion q = math::quaternion_from_basis(cx, cy, cz);
  HS_EXPECT_VEC(math::rotate(math::Vector(1, 0, 0), q), cx, 1e-5f);
  HS_EXPECT_VEC(math::rotate(math::Vector(0, 1, 0), q), cy, 1e-5f);
  HS_EXPECT_VEC(math::rotate(math::Vector(0, 0, 1), q), cz, 1e-5f);
  HS_EXPECT_NEAR(q.magnitude(), 1.0f, 2e-6f);

  for (const math::Vector AXIS :
       {math::Vector(1.0f, 0.2f, 0.3f), math::Vector(0.3f, 1.0f, 0.2f),
        math::Vector(0.2f, 0.3f, 1.0f)}) {
    const auto rotation = math::make_rotation(AXIS.normalized(), 2.8f);
    const auto x = math::rotate(math::X_AXIS, rotation);
    const auto y = math::rotate(math::Y_AXIS, rotation);
    const auto z = math::rotate(math::Z_AXIS, rotation);
    HS_EXPECT_LT(x.x + y.y + z.z, 0.0f);
    const auto restored = math::quaternion_from_basis(x, y, z);
    HS_EXPECT_VEC(math::rotate(math::X_AXIS, restored), x, 1e-5f);
    HS_EXPECT_VEC(math::rotate(math::Y_AXIS, restored), y, 1e-5f);
    HS_EXPECT_VEC(math::rotate(math::Z_AXIS, restored), z, 1e-5f);
  }

  // trace <= 0 branch: 180° rotation about Z (diagonal = (-1,-1,1)).
  math::Quaternion qz = math::quaternion_from_basis(
      math::Vector(-1, 0, 0), math::Vector(0, -1, 0), math::Vector(0, 0, 1));
  HS_EXPECT_VEC(math::rotate(math::Vector(1, 0, 0), qz), math::Vector(-1, 0, 0),
                1e-5f);
  HS_EXPECT_VEC(math::rotate(math::Vector(0, 0, 1), qz), math::Vector(0, 0, 1),
                1e-5f);
}

/**
 * @brief Verifies rotate(v, q): identity, length preservation, and the
 *        composition law rotate(rotate(v,q1),q2) == rotate(v, q2*q1).
 */
inline void test_rotate() {
  math::Vector v(1, 2, 3);
  HS_EXPECT_VEC(math::rotate(v, math::Quaternion(1, 0, 0, 0)), v, 1e-6f);

  math::Quaternion q =
      math::make_rotation(math::Vector(1, 2, 3).normalized(), 1.234f);
  math::Vector r = math::rotate(v, q);
  HS_EXPECT_NEAR(r.length(), v.length(), 1e-5f);
  HS_EXPECT_VEC(math::rotate(v, math::Quaternion(0, 0, 0, 1)),
                math::Vector(-1, -2, 3), 1e-6f);

  // Composition: rotate(rotate(v, q1), q2) == rotate(v, q2 * q1).
  math::Quaternion q1 = math::make_rotation(math::Vector(0, 1, 0), 0.3f);
  math::Quaternion q2 = math::make_rotation(math::Vector(1, 0, 0), 0.5f);
  math::Vector via_sequential = math::rotate(math::rotate(v, q1), q2);
  math::Vector via_composed = math::rotate(v, q2 * q1);
  HS_EXPECT_VEC(via_sequential, via_composed, 1e-5f);
}

/** @brief Rotation matrices match quaternion rotations and invert by transposition. */
inline void test_rotation_matrix_matches_rotate() {
  const math::Vector axes[] = {math::Vector(1, 0, 0), math::Vector(0, 1, 0),
                               math::Vector(0, 0, 1),
                               math::Vector(1, 2, 3).normalized(),
                               math::Vector(-2, 0.5f, 1).normalized()};
  const math::Vector SAMPLES[] = {math::Vector(1, 0, 0), math::Vector(0, 1, 0),
                                  math::Vector(0, 0, 1), math::Vector(1, 2, 3),
                                  math::Vector(-4, 0.25f, 2)};

  for (const math::Vector &axis : axes) {
    for (int i = 0; i <= 12; ++i) {
      float angle = (2.0f * math::PI_F * i) / 12.0f;
      math::Quaternion q = math::make_rotation(axis, angle);
      math::RotationMatrix m(q);
      for (const math::Vector &v : SAMPLES) {
        const auto rotated = m.apply(v);
        HS_EXPECT_VEC(rotated, math::rotate(v, q), 1e-4f);
        HS_EXPECT_VEC(m.apply_inverse(rotated), v, 1e-4f);
      }
      HS_EXPECT_NEAR(math::dot(m.r0, m.r0), 1.0f, 1e-5f);
      HS_EXPECT_NEAR(math::dot(m.r1, m.r1), 1.0f, 1e-5f);
      HS_EXPECT_NEAR(math::dot(m.r2, m.r2), 1.0f, 1e-5f);
      HS_EXPECT_NEAR(math::dot(m.r0, m.r1), 0.0f, 1e-5f);
      HS_EXPECT_NEAR(math::dot(m.r0, m.r2), 0.0f, 1e-5f);
      HS_EXPECT_NEAR(math::dot(m.r1, m.r2), 0.0f, 1e-5f);
    }
  }
}

/** @brief Verifies relative rotations map between world orientations. */
inline void test_rotation_between_orientations() {
  const math::RotationMatrix from(
      math::make_rotation(math::Vector(1, 2, 3).normalized(), 0.7f));
  const math::RotationMatrix to(
      math::make_rotation(math::Vector(-2, 1, 0.5f).normalized(), -1.2f));
  const auto transition = math::rotation_between(from, to);
  for (const math::Vector value :
       {math::X_AXIS, math::Y_AXIS, math::Z_AXIS, math::Vector(2, -3, 0.5f)}) {
    HS_EXPECT_VEC(transition.apply(from.apply(value)), to.apply(value), 3e-6f);
    HS_EXPECT_VEC(math::rotation_between(to, from).apply(to.apply(value)),
                  from.apply(value), 3e-6f);
  }
}

// ============================================================================
// slerp
// ============================================================================

/**
 * @brief Verifies Vector slerp: endpoints, the unit-sphere midpoint, the
 *        near-identical lerp fallback, and the antipodal degenerate case.
 */
inline void test_vector_slerp() {
  math::Vector a(1, 0, 0), b(0, 1, 0);
  HS_EXPECT_VEC(math::slerp(a, b, 0.0f), a, 5e-3f);
  HS_EXPECT_VEC(math::slerp(a, b, 1.0f), b, 5e-3f);

  // Midpoint on unit sphere is (√2/2, √2/2, 0)
  math::Vector mid = math::slerp(a, b, 0.5f);
  HS_EXPECT_NEAR(mid.length(), 1.0f, 1e-3f);
  HS_EXPECT_NEAR(mid.x, std::sqrt(2.0f) * 0.5f, 5e-3f);
  HS_EXPECT_NEAR(mid.y, std::sqrt(2.0f) * 0.5f, 5e-3f);
  HS_EXPECT_NEAR(mid.z, 0.0f, 5e-3f);
  for (const float t : {0.25f, 0.75f}) {
    const float angle = t * math::PI_F * 0.5f;
    HS_EXPECT_VEC(math::slerp(a, b, t),
                  math::Vector(std::cos(angle), std::sin(angle), 0.0f), 2e-3f);
  }

  // Nearly-identical vectors take the normalized-lerp fallback.
  math::Vector v1(1, 0, 0);
  math::Vector v2 = math::Vector(1.0f, 0.01f, 0.0f).normalized();
  HS_EXPECT_GT(math::dot(v1, v2), 1.0f - math::TOLERANCE);
  math::Vector lerp_result = math::slerp(v1, v2, 0.5f);
  HS_EXPECT_NEAR(lerp_result.length(), 1.0f, 1e-6f);
  HS_EXPECT_VEC(math::slerp(v1, v2, 0.0f), v1, 1e-6f);
  HS_EXPECT_VEC(math::slerp(v1, v2, 1.0f), v2, 1e-6f);
  HS_EXPECT_VEC(lerp_result, (v1 + v2).normalized(), 1e-6f);
  HS_EXPECT_VEC(math::slerp(v1, v2, 0.25f),
                (v1 + (v2 - v1) * 0.25f).normalized(), 1e-6f);

  const math::Vector same = math::Vector(0.2f, -0.6f, 0.75f).normalized();
  for (int step = 0; step <= 4; ++step) {
    const float t = static_cast<float>(step) / 4.0f;
    HS_EXPECT_VEC(math::slerp(same, same, t), same, 1e-6f);
  }

  // Antipodal: slerp picks a perpendicular axis; the midpoint must not collapse
  // onto p.
  math::Vector p(0, 1, 0), ap(0, -1, 0);
  HS_EXPECT_VEC(math::slerp(p, ap, 0.0f), p, 5e-3f);
  HS_EXPECT_VEC(math::slerp(p, ap, 1.0f), ap, 5e-3f);
  float previous = math::dot(math::slerp(p, ap, 0.0f), p);
  for (int step = 1; step <= 16; ++step) {
    const float t = static_cast<float>(step) / 16.0f;
    const math::Vector interpolated = math::slerp(p, ap, t);
    HS_EXPECT_NEAR(interpolated.length(), 1.0f, 1e-3f);
    const float current = math::dot(interpolated, p);
    HS_EXPECT_GT(previous, current);
    previous = current;
  }
  HS_EXPECT_NEAR(previous, -1.0f, 5e-3f);
  HS_EXPECT_NEAR(math::dot(math::slerp(p, ap, 0.5f), p), 0.0f, 5e-3f);

  const math::Vector normalized = math::Vector(1, 1, 1).normalized();
  HS_EXPECT_VEC(math::slerp(normalized, -normalized, 0.0f), normalized, 1e-5f);
  HS_EXPECT_VEC(math::slerp(normalized, -normalized, 1.0f), -normalized, 1e-5f);
  for (int step = 1; step < 16; ++step) {
    const float t = static_cast<float>(step) / 16.0f;
    const math::Vector interpolated = math::slerp(normalized, -normalized, t);
    HS_EXPECT_NEAR(interpolated.length(), 1.0f, 1e-5f);
    HS_EXPECT_NEAR(math::dot(interpolated, normalized),
                   std::cos(math::PI_F * t), 1e-4f);
  }
  const math::Vector nearby = math::Vector(-1, -0.99f, -1).normalized();
  HS_EXPECT_VEC(math::slerp(normalized, nearby, 0.0f), normalized, 1e-5f);
  HS_EXPECT_VEC(math::slerp(normalized, nearby, 1.0f), nearby, 1e-5f);
  HS_EXPECT_VEC(math::slerp(normalized, nearby, 0.5f),
                (normalized + nearby).normalized(), 1e-4f);
  for (const auto &axis : {math::Y_AXIS, math::Z_AXIS}) {
    const math::Vector end = (-a + axis * 0.0002f).normalized();
    HS_EXPECT_VEC(math::slerp(a, end, 0.5f), axis + a * 0.0001f, 1e-5f);
    HS_EXPECT_VEC(math::slerp(a, end, 0.0f), a, 1e-5f);
    HS_EXPECT_VEC(math::slerp(a, end, 1.0f), end, 1e-5f);
  }
}

/**
 * @brief Verifies nlerp_unit: endpoints, the unit-length midpoint, and the
 *        cancelling-blend fallback at math::EPS_BLEND_LEN_SQ.
 */
inline void test_vector_nlerp_unit() {
  const math::Vector A(1, 0, 0), B(0, 1, 0);
  HS_EXPECT_VEC(math::nlerp_unit(A, B, 0.0f), A, 1e-5f);
  HS_EXPECT_VEC(math::nlerp_unit(A, B, 1.0f), B, 1e-5f);

  const math::Vector mid = math::nlerp_unit(A, B, 0.5f);
  HS_EXPECT_NEAR(mid.x, std::sqrt(2.0f) * 0.5f, 1e-5f);
  HS_EXPECT_NEAR(mid.y, std::sqrt(2.0f) * 0.5f, 1e-5f);
  HS_EXPECT_NEAR(mid.z, 0.0f, 1e-5f);

  for (int i = 0; i <= 10; ++i)
    HS_EXPECT_NEAR(
        math::nlerp_unit(A, B, static_cast<float>(i) / 10.0f).length(), 1.0f,
        1e-5f);

  // Antipodal endpoints cancel: the blend carries no direction, so it holds a.
  const math::Vector P(0, 1, 0), AP(0, -1, 0);
  HS_EXPECT_VEC(math::nlerp_unit(P, AP, 0.5f), P, 1e-5f);
  HS_EXPECT_VEC(math::nlerp_unit(P, AP, 0.5f + 1e-5f), P, 1e-5f);
  HS_EXPECT_VEC(math::nlerp_unit(P, AP, 0.5f + 1e-3f), AP, 1e-5f);

  // Near-antipodal but non-cancelling: the residual still resolves to a unit
  // direction.
  const math::Vector near_ap = math::Vector(0.01f, -1.0f, 0.0f).normalized();
  HS_EXPECT_NEAR(math::nlerp_unit(P, near_ap, 0.5f).length(), 1.0f, 1e-4f);
}

/**
 * @brief Verifies Quaternion slerp: endpoints (q and -q are the same
 *        orientation), unit-length interpolants, the q^0.5-squared==q property,
 *        and the long_way (long-arc) variant.
 */
inline void test_quaternion_slerp() {
  math::Quaternion id(1, 0, 0, 0);
  math::Quaternion q =
      math::make_rotation(math::Vector(0, 1, 0), math::PI_F * 0.5f);

  HS_EXPECT_QUAT(math::slerp(id, q, 0.0f), id, 1e-5f);

  // t=1 may return -q; |dot| == 1 since q and -q are the same orientation.
  math::Quaternion s1 = math::slerp(id, q, 1.0f);
  HS_EXPECT_NEAR(std::abs(math::dot(s1, q)), 1.0f, 1e-5f);

  for (float t : {0.25f, 0.75f}) {
    const math::Quaternion expected =
        math::make_rotation(math::Y_AXIS, math::PI_F * 0.5f * t);
    HS_EXPECT_NEAR(std::abs(math::dot(math::slerp(id, q, t), expected)), 1.0f,
                   1e-6f);
  }

  math::Quaternion half = math::slerp(id, q, 0.5f);
  HS_EXPECT_NEAR(half.magnitude(), 1.0f, 1e-3f);

  // Composing half with itself recovers q (q^0.5 squared = q).
  math::Vector v(1, 0, 0);
  math::Vector r_twice = math::rotate(math::rotate(v, half), half);
  math::Vector r_full = math::rotate(v, q);
  HS_EXPECT_VEC(r_twice, r_full, 1e-5f);

  // long_way negates the start: t=0 returns -id, and its midpoint differs from
  // the short-arc one.
  math::Quaternion long_start = math::slerp(id, q, 0.0f, true);
  HS_EXPECT_QUAT(long_start, -id, 1e-5f);

  math::Quaternion mid_short = math::slerp(id, q, 0.5f, false);
  math::Quaternion mid_long = math::slerp(id, q, 0.5f, true);
  HS_EXPECT_TRUE(std::isfinite(mid_short.magnitude()));
  HS_EXPECT_TRUE(std::isfinite(mid_long.magnitude()));
  HS_EXPECT_FALSE(approx_quat(mid_short, mid_long, 1e-2f));

  // Identical endpoints on the long arc drive d to -1 via the sign fixup; the
  // fallback must stay unit.
  math::Quaternion long_degenerate = math::slerp(q, q, 0.5f, true);
  HS_EXPECT_NEAR(long_degenerate.magnitude(), 1.0f, 1e-3f);

  const math::Quaternion normalized = math::Quaternion(1, 1, 1, 0).normalized();
  HS_EXPECT_QUAT(math::slerp(normalized, normalized, 0.0f, true), -normalized,
                 1e-5f);
  HS_EXPECT_QUAT(math::slerp(normalized, normalized, 1.0f, true), normalized,
                 1e-5f);
  for (int step = 1; step < 16; ++step) {
    const float t = static_cast<float>(step) / 16.0f;
    const math::Quaternion interpolated =
        math::slerp(normalized, normalized, t, true);
    HS_EXPECT_NEAR(interpolated.magnitude(), 1.0f, 1e-5f);
    HS_EXPECT_NEAR(math::dot(interpolated, -normalized),
                   std::cos(math::PI_F * t), 1e-5f);
  }
  const math::Quaternion nearby = math::Quaternion(1, 0.99f, 1, 0).normalized();
  HS_EXPECT_QUAT(math::slerp(normalized, nearby, 0.0f, true), -normalized,
                 1e-5f);
  HS_EXPECT_QUAT(math::slerp(normalized, nearby, 1.0f, true), nearby, 1e-5f);
  HS_EXPECT_QUAT(math::slerp(normalized, nearby, 0.5f, true),
                 (nearby - normalized).normalized(), 1e-4f);
  for (const auto &axis : {math::Y_AXIS, math::Z_AXIS}) {
    const math::Quaternion end =
        math::Quaternion(1, 0, axis.y * 0.0002f, axis.z * 0.0002f).normalized();
    const math::Quaternion mid = math::slerp(id, end, 0.5f, true);
    HS_EXPECT_VEC(mid.v, axis, 1e-5f);
    HS_EXPECT_NEAR(mid.r, -0.0001f, 1e-5f);
    HS_EXPECT_QUAT(math::slerp(id, end, 0.0f, true), -id, 1e-5f);
    HS_EXPECT_QUAT(math::slerp(id, end, 1.0f, true), end, 1e-5f);
  }
}

/**
 * @brief Scaling a rotation delta preserves its axis and scales its angular
 * travel.
 */
inline void test_scaled_rotation_delta() {
  const math::Quaternion id;
  const math::Quaternion q =
      math::make_rotation(math::Vector(0, 1, 0), math::PI_F * 0.5f);

  // Both extremes are exact.
  HS_EXPECT_QUAT(math::scaled_rotation_delta(q, 1.0f), q, 1e-6f);
  HS_EXPECT_QUAT(math::scaled_rotation_delta(q, 0.0f), id, 1e-6f);
  // Identity in, identity out, at any fraction.
  HS_EXPECT_QUAT(math::scaled_rotation_delta(id, 0.5f), id, 1e-5f);

  // Half the arc, applied twice, recovers the full delta.
  const math::Quaternion half = math::scaled_rotation_delta(q, 0.5f);
  HS_EXPECT_NEAR(half.magnitude(), 1.0f, 1e-3f);
  const math::Vector V(1, 0, 0);
  HS_EXPECT_VEC(math::rotate(math::rotate(V, half), half), math::rotate(V, q),
                1e-5f);

  // Off the midpoint, the scaled delta turns by that fraction of the arc.
  for (const float amount : {0.25f, 0.75f}) {
    HS_EXPECT_QUAT(
        math::scaled_rotation_delta(q, amount),
        math::make_rotation(math::Vector(0, 1, 0), math::PI_F * 0.5f * amount),
        1e-6f);
  }

  // The scaled turn is monotone in amount: the angle away from the start grows.
  float previous = -1.0f;
  for (int step = 0; step <= 8; ++step) {
    const float amount = static_cast<float>(step) / 8.0f;
    const math::Quaternion scaled = math::scaled_rotation_delta(q, amount);
    HS_EXPECT_NEAR(scaled.magnitude(), 1.0f, 1e-3f);
    const float turned = 1.0f - math::dot(math::rotate(V, scaled), V);
    HS_EXPECT_GT(turned, previous);
    previous = turned;
  }
}

/** @brief World-space deltas turn the already rotated direction. */
inline void test_absorb_rotation_delta() {
  constexpr float ANGLE = 0.5f * math::PI_F;
  const auto first = math::make_rotation(math::X_AXIS, ANGLE);
  const auto second = math::make_rotation(math::Y_AXIS, ANGLE);
  for (float amount : {1.0f, 0.25f}) {
    const auto combined = math::absorb_rotation_delta(second, amount, first);
    const auto turn = math::make_rotation(math::Y_AXIS, amount * ANGLE);
    HS_EXPECT_VEC(math::rotate(math::Y_AXIS, combined),
                  math::rotate(math::rotate(math::Y_AXIS, first), turn), 1e-5f);
  }
}

// ============================================================================
// Stereographic projection
// ============================================================================

/**
 * @brief Verifies stereo/inv_stereo roundtrips plus the pole handling.
 * @details The north pole maps to the STEREO_INF sentinel, the pole cap
 *          preserves azimuth at that magnitude, and the south pole corresponds
 *          to the plane origin.
 */
inline void test_stereo_roundtrip() {
  math::Vector samples[] = {
      math::Vector(1, 0, 0),
      math::Vector(0, 0, 1),
      math::Vector(-1, 0, 0),
      math::Vector(0, -1, 0),
      math::Vector(0.6f, 0.0f, 0.8f),
      math::Vector(0.5f, 0.5f, 0.7071f).normalized(),
  };
  for (const math::Vector &v : samples) {
    math::Complex z = projections::stereo(v);
    math::Vector back = projections::inv_stereo(z);
    HS_EXPECT_VEC(back, v, 1e-5f);
  }
  for (const math::Vector &v :
       {samples[0], samples[1], samples[3], samples[4]}) {
    const auto z = projections::stereo(v);
    HS_EXPECT_EQ(z.re, v.x);
    HS_EXPECT_EQ(z.im, v.z);
  }

  // North pole maps to the infinity sentinel (azimuth undefined → +real axis).
  math::Complex zN = projections::stereo(math::Vector(0, 1, 0));
  HS_EXPECT_EQ(zN.re, projections::STEREO_INF);
  HS_EXPECT_EQ(zN.im, 0.0f);

  // Inside the pole cap (denom < STEREO_POLE_EPS) the sentinel preserves the
  // (x,z) azimuth at magnitude STEREO_INF.
  // At this scale the unit vector's y rounds to 1, so denom is exactly zero.
  math::Vector nearPole = math::Vector(6e-5f, 1.0f, 2.1e-5f).normalized();
  math::Complex zCap = projections::stereo(nearPole);
  HS_EXPECT_NEAR(std::sqrt(zCap.re * zCap.re + zCap.im * zCap.im),
                 projections::STEREO_INF, 1.0f);
  HS_EXPECT_NEAR(std::atan2(zCap.im, zCap.re),
                 std::atan2(nearPole.z, nearPole.x), 1e-3f);

  // The cap boundary is the crossover where the raw quotient would reach the
  // sentinel, not a step: outside it the projection stays below STEREO_INF.
  const float y = std::nextafter(1.0f, 0.0f);
  const math::Complex z_out =
      projections::stereo(math::Vector(std::sqrt(1.0f - y * y), y, 0.0f));
  const float radius = std::sqrt(z_out.re * z_out.re + z_out.im * z_out.im);
  HS_EXPECT_GT(radius, projections::STEREO_INF_RECOGNIZE);
  HS_EXPECT_LT(radius, projections::STEREO_INF);

  // Large complex magnitude maps back to north pole.
  math::Vector pole =
      projections::inv_stereo(math::Complex(projections::STEREO_INF, 0));
  HS_EXPECT_VEC(pole, math::Vector(0, 1, 0), 1e-3f);

  // Plane origin maps to south pole.
  HS_EXPECT_VEC(projections::inv_stereo(math::Complex(0, 0)),
                math::Vector(0, -1, 0), 1e-3f);
}

// ============================================================================
// Complex
// ============================================================================

/**
 * @brief Verifies ordinary complex arithmetic and finite underflow division.
 */
inline void test_complex_arithmetic() {
  HS_EXPECT_COMPLEX(math::Complex(3e-38f, 4e-38f) / math::Complex(2e-38f, 0),
                    math::Complex(1.5f, 2.0f), 1e-6f);
  const float TINY = std::numeric_limits<float>::denorm_min();
  HS_EXPECT_COMPLEX(math::Complex(TINY, TINY) / math::Complex(TINY, 0),
                    math::Complex(1.0f, 1.0f), 1e-6f);
  const math::Complex large(1e30f, -2e30f);
  HS_EXPECT_COMPLEX(large / large, math::Complex(1, 0), 1e-6f);
  HS_EXPECT_COMPLEX(large / large.conjugate(), math::Complex(-0.6f, -0.8f),
                    1e-6f);
  constexpr math::Complex VALUE(3.0f, -4.0f);
  static_assert(VALUE.squared_magnitude() == 25.0f);
  static_assert(-VALUE == math::Complex(-3.0f, 4.0f));
  static_assert(VALUE * 0.5f == math::Complex(1.5f, -2.0f));
  static_assert(-2.0f * VALUE == math::Complex(-6.0f, 8.0f));
  static_assert(VALUE.conjugate() == math::Complex(3.0f, 4.0f));
  static_assert(VALUE.conjugate().conjugate() == VALUE);
  static_assert(math::Complex(0.0f, -0.0f) == math::Complex(-0.0f, 0.0f));
  static_assert(math::Complex(1.0f, 0.0f) != math::Complex(1.00001f, 0.0f));
  HS_EXPECT_EQ(VALUE.magnitude(), 5.0f);
  HS_EXPECT_EQ(VALUE * VALUE.conjugate(), math::Complex(25.0f, 0.0f));
  const math::Complex nonfinite(std::numeric_limits<float>::quiet_NaN(), 0);
  HS_EXPECT_FALSE(nonfinite == nonfinite.conjugate());
  for (float numerator : {0.0f, 1.0f, 1e15f}) {
    const math::Complex quotient =
        math::Complex(numerator, 0) / math::Complex(1e-23f, 0);
    HS_EXPECT_TRUE(std::isfinite(quotient.re));
    HS_EXPECT_EQ(quotient.im, 0.0f);
    HS_EXPECT_NEAR(quotient.re * 1e-23f / std::max(numerator, 1.0f),
                   numerator == 0.0f ? 0.0f : 1.0f, 2e-6f);
  }
  const math::Complex diagonal =
      math::Complex(1, 0) / math::Complex(1e-23f, 1e-23f);
  HS_EXPECT_NEAR(diagonal.re * 1e-23f, 0.5f, 2e-6f);
  HS_EXPECT_NEAR(diagonal.im * 1e-23f, -0.5f, 2e-6f);
  for (const float divisor : {3e-23f, 1e-21f}) {
    const math::Complex quotient =
        math::Complex(1, 0) / math::Complex(divisor, 0);
    HS_EXPECT_NEAR(quotient.re * divisor, 1.0f, 2e-6f);
    HS_EXPECT_EQ(quotient.im, 0.0f);
  }
  math::Complex a(1, 2), b(3, 4);

  HS_EXPECT_COMPLEX(a + b, math::Complex(4, 6), 1e-6f);
  HS_EXPECT_COMPLEX(a - b, math::Complex(-2, -2), 1e-6f);
  // (1+2i)(3+4i) = 3 + 4i + 6i + 8i² = -5 + 10i
  HS_EXPECT_COMPLEX(a * b, math::Complex(-5, 10), 1e-5f);

  // operator/ is ordinary complex division: (a / b) * b ≈ a.
  math::Complex q = a / b;
  HS_EXPECT_COMPLEX(q * b, a, 1e-4f);

  HS_EXPECT_COMPLEX(a * math::Complex(1, 0), a, 1e-6f);
}

/** @brief Cube grid coordinates are invariant under subnormal rescaling. */
inline void test_cube_grid_projection() {
  const auto last = math::project_equiangular_cube_grid({1, 1, 1}, 65536);
  HS_EXPECT_EQ(last.cell_x, 65535);
  HS_EXPECT_EQ(last.cell_y, 65535);
  HS_EXPECT_EQ(last.fx, 1.0f);
  HS_EXPECT_EQ(last.fy, 1.0f);
  const auto zero = math::project_equiangular_cube_face({});
  HS_EXPECT_EQ(zero.u, 0.5f);
  HS_EXPECT_EQ(zero.v, 0.5f);
  for (const auto &direction :
       {math::X_AXIS, math::Vector(1.0f, -0.5f, 0.25f)}) {
    const auto unit = math::project_equiangular_cube_grid(direction, 9);
    const auto tiny =
        math::project_equiangular_cube_grid(direction * 0x1p-130f, 9);
    HS_EXPECT_EQ(tiny.face, unit.face);
    HS_EXPECT_EQ(tiny.cell_x, unit.cell_x);
    HS_EXPECT_EQ(tiny.cell_y, unit.cell_y);
    HS_EXPECT_NEAR(tiny.fx, unit.fx, 1e-6f);
    HS_EXPECT_NEAR(tiny.fy, unit.fy, 1e-6f);
  }
}

/** @brief The principal square root and logarithm handle finite float extremes. */
inline void test_complex_principal_root_extremes() {
  constexpr float LARGE = std::numeric_limits<float>::max();
  constexpr float SMALL = std::numeric_limits<float>::denorm_min();
  for (const math::Complex &z :
       {math::Complex(LARGE, LARGE), math::Complex(-LARGE, -LARGE),
        math::Complex(SMALL, 0.0f)}) {
    const auto logarithm = math::clog(z);
    const auto expected_log = std::log(std::complex<double>(z.re, z.im));
    HS_EXPECT_NEAR(logarithm.re, expected_log.real(), 1e-5);
    HS_EXPECT_NEAR(logarithm.im, expected_log.imag(), 1e-6);
    const auto expected = std::sqrt(std::complex<double>(z.re, z.im));
    const auto result = math::csqrt(z);
    HS_EXPECT_NEAR(result.re, expected.real(),
                   std::abs(expected.real()) * 1e-6);
    HS_EXPECT_NEAR(result.im, expected.imag(),
                   std::abs(expected.imag()) * 1e-6);
  }
}

/** @brief Shared complex hyperbolics preserve small and large finite terms. */
inline void test_complex_hyperbolic_extremes() {
  for (float im : {0.0f, -0.0f}) {
    const auto expected = std::acosh(std::complex<double>(-2.0, im));
    const auto actual = math::cacosh({-2.0f, im});
    HS_EXPECT_NEAR(actual.re, expected.real(), 1e-6);
    HS_EXPECT_NEAR(actual.im, expected.imag(), 1e-6);
  }
  for (float input : {-89.0f, -1e-8f, 1e-8f, 89.0f}) {
    const auto [c, s] = math::ccosh_csinh({input, 0.0f});
    const double expected_c = std::cosh(static_cast<double>(input));
    const double expected_s = std::sinh(static_cast<double>(input));
    HS_EXPECT_NEAR(c.re, expected_c, expected_c * 1e-6);
    HS_EXPECT_NEAR(s.re, expected_s, std::abs(expected_s) * 1e-6);
    HS_EXPECT_EQ(c.im, 0.0f);
    HS_EXPECT_EQ(s.im, 0.0f);
  }
}

/** @brief Projection division preserves finite ratios and singular directions. */
inline void test_project_div_conventions() {
  const math::Complex A(1, 2), B(3, 4);
  for (const float divisor : {3e-23f, 1e-21f}) {
    HS_EXPECT_COMPLEX(math::project_div(math::Complex(divisor, divisor),
                                        math::Complex(divisor, 0)),
                      math::Complex(1, 1), 2e-6f);
  }
  HS_EXPECT_COMPLEX(math::project_div(A, B), A / B, 1e-6f);
  const math::Complex LARGE(1e20f, 0.0f);
  HS_EXPECT_COMPLEX(math::project_div(LARGE, LARGE), math::Complex(1, 0),
                    1e-6f);

  // project_div convention: 0 / 0 → 0.
  HS_EXPECT_COMPLEX(math::project_div(math::Complex(0, 0), math::Complex(0, 0)),
                    math::Complex(0, 0), 1e-6f);

  // project_div convention: nonzero / 0 → large magnitude in the numerator
  // direction.
  math::Complex inf_dir =
      math::project_div(math::Complex(1, 0), math::Complex(0, 0));
  HS_EXPECT_TRUE(std::abs(inf_dir.re) > 1e3f);

  // A saturating quotient over a nonzero divisor keeps the quotient's
  // direction: 1e4 / -i = 1e4 i.
  HS_EXPECT_COMPLEX(
      math::project_div(math::Complex(1e4f, 0), math::Complex(0, -1)),
      math::Complex(0, projections::STEREO_INF), 1e-1f);
  HS_EXPECT_COMPLEX(
      math::project_div(math::Complex(3e30f, 4e30f), math::Complex(1e-30f, 0)),
      math::Complex(0.6f * projections::STEREO_INF,
                    0.8f * projections::STEREO_INF),
      1e-1f);

  // A divisor whose squared magnitude underflows is still a divisor, so a
  // tiny-but-equal homogeneous pair divides to 1 rather than to the sentinel.
  const math::Complex TINY(1e-30f, 0.0f);
  HS_EXPECT_COMPLEX(math::project_div(TINY, TINY), math::Complex(1, 0), 1e-6f);
  HS_EXPECT_COMPLEX(math::project_div(math::Complex(3e-30f, 4e-30f), TINY),
                    math::Complex(3, 4), 1e-5f);
  // A normal numerator over that same divisor is still the point at infinity.
  math::Complex underflow_inf = math::project_div(math::Complex(1, 0), TINY);
  HS_EXPECT_NEAR(underflow_inf.re, projections::STEREO_INF, 1e-1f);
  HS_EXPECT_NEAR(underflow_inf.im, 0.0f, 1e-6f);
}

// ============================================================================
// Mobius
// ============================================================================

/**
 * @brief Verifies MobiusParams constructors (8-float, 4-Complex, identity
 *        default) and that the a,b,c,d coefficients land in order.
 */
inline void test_mobius_params_accessors() {
  math::MobiusParams p(1, 2, 3, 4, 5, 6, 7, 8);
  HS_EXPECT_COMPLEX(p.a, math::Complex(1, 2), 0.0f);
  HS_EXPECT_COMPLEX(p.b, math::Complex(3, 4), 0.0f);
  HS_EXPECT_COMPLEX(p.c, math::Complex(5, 6), 0.0f);
  HS_EXPECT_COMPLEX(p.d, math::Complex(7, 8), 0.0f);

  math::MobiusParams q(math::Complex(1, 2), math::Complex(3, 4),
                       math::Complex(5, 6), math::Complex(7, 8));
  HS_EXPECT_COMPLEX(q.a, math::Complex(1, 2), 0.0f);
  HS_EXPECT_COMPLEX(q.b, math::Complex(3, 4), 0.0f);
  HS_EXPECT_COMPLEX(q.c, math::Complex(5, 6), 0.0f);
  HS_EXPECT_COMPLEX(q.d, math::Complex(7, 8), 0.0f);

  // Identity Mobius default: a=d=1, b=c=0.
  math::MobiusParams id;
  HS_EXPECT_COMPLEX(id.a, math::Complex(1, 0), 0.0f);
  HS_EXPECT_COMPLEX(id.b, math::Complex(0, 0), 0.0f);
  HS_EXPECT_COMPLEX(id.c, math::Complex(0, 0), 0.0f);
  HS_EXPECT_COMPLEX(id.d, math::Complex(1, 0), 0.0f);
}

/**
 * @brief Verifies mobius(z, params): identity, pure translation, pure scaling,
 *        and the inverting c != 0 branch including its pole.
 */
inline void test_mobius_transform() {
  for (float scale :
       {1e-8f, 1e-30f, 1e20f, std::numeric_limits<float>::max()}) {
    const math::MobiusParams identity(scale, 0, 0, 0, 0, 0, scale, 0);
    for (const auto &point :
         {math::X_AXIS, math::Y_AXIS, -math::Y_AXIS, math::Z_AXIS})
      HS_EXPECT_VEC(math::mobius_transform(point, identity), point, 1e-6f);
  }
  math::Complex z(0.3f, 0.7f);

  math::MobiusParams id;
  HS_EXPECT_COMPLEX(math::mobius(z, id), z, 1e-4f);

  // Pure translation: (1·z + (2 - i)) / (0·z + 1) = z + (2 - i)
  math::MobiusParams trans(1, 0, 2.0f, -1.0f, 0, 0, 1, 0);
  HS_EXPECT_COMPLEX(math::mobius(z, trans),
                    math::Complex(z.re + 2.0f, z.im - 1.0f), 1e-4f);

  // Pure scaling: (3·z) / 1 = 3z
  math::MobiusParams scl(3, 0, 0, 0, 0, 0, 1, 0);
  HS_EXPECT_COMPLEX(math::mobius(z, scl),
                    math::Complex(z.re * 3.0f, z.im * 3.0f), 1e-4f);

  // Inversion: 1/z = conj(z) / |z|^2.
  math::MobiusParams inv(0, 0, 1, 0, 1, 0, 0, 0);
  const float r2 = z.re * z.re + z.im * z.im;
  HS_EXPECT_COMPLEX(math::mobius(z, inv), math::Complex(z.re / r2, -z.im / r2),
                    1e-4f);

  // General c != 0: (z + 1) / (z - 1).
  math::MobiusParams gen(1, 0, 1, 0, 1, 0, -1, 0);
  HS_EXPECT_COMPLEX(math::mobius(z, gen),
                    math::Complex(-0.42857143f, -1.42857143f), 1e-4f);

  // Its pole z = -d/c = 1 vanishes the denominator: project_div substitutes the
  // point at infinity along the numerator's direction, which inv_stereo reads
  // back as the north pole.
  math::Complex at_pole = math::mobius(math::Complex(1, 0), gen);
  HS_EXPECT_NEAR(at_pole.re, projections::STEREO_INF, 1.0f);
  HS_EXPECT_NEAR(at_pole.im, 0.0f, 1e-4f);
  HS_EXPECT_VEC(projections::inv_stereo(at_pole), math::Vector(0, 1, 0), 1e-6f);

  // A pole of the degenerate map (ad - bc == 0) is the indeterminate 0/0 form.
  math::MobiusParams degenerate(1, 0, -1, 0, 1, 0, -1, 0);
  HS_EXPECT_COMPLEX(math::mobius(math::Complex(1, 0), degenerate),
                    math::Complex(0, 0), 0.0f);
}

// ============================================================================
// Gnomonic
// ============================================================================

/**
 * @brief Verifies gnomonic/inv_gnomonic roundtrips (hemisphere sign passed
 *        explicitly), the pole pre-image, saturated-input equator return, and
 *        near-equator clamping.
 */
inline void test_gnomonic_roundtrip() {
  math::Vector vUp = math::Vector(0.3f, 0.8f, 0.4f).normalized();
  math::Complex zUp = projections::gnomonic(vUp);
  math::Vector vUp_back = projections::inv_gnomonic(zUp, 1.0f);
  HS_EXPECT_VEC(vUp_back, vUp, 5e-3f);

  // Lower hemisphere: the hemisphere sign is passed to inv_gnomonic explicitly.
  math::Vector vDn = math::Vector(0.3f, -0.8f, 0.4f).normalized();
  math::Complex zDn = projections::gnomonic(vDn);
  math::Vector vDn_back = projections::inv_gnomonic(zDn, -1.0f);
  HS_EXPECT_VEC(vDn_back, vDn, 5e-3f);

  // North-pole pre-image: gnomonic(0,1,0) = (0, 0); inv → (0, 1, 0)
  HS_EXPECT_COMPLEX(projections::gnomonic(math::Vector(0, 1, 0)),
                    math::Complex(0, 0), 1e-4f);
  HS_EXPECT_VEC(projections::inv_gnomonic(math::Complex(0, 0), 1.0f),
                math::Vector(0, 1, 0), 1e-6f);

  // Saturated input → the equator point in the direction of z, sign-dependent
  // (gnomonic's singularity is the equator, not a pole).
  HS_EXPECT_VEC(projections::inv_gnomonic(
                    math::Complex(projections::STEREO_INF, 0), 1.0f),
                math::Vector(1, 0, 0), 1e-3f);
  HS_EXPECT_VEC(projections::inv_gnomonic(
                    math::Complex(projections::STEREO_INF, 0), -1.0f),
                math::Vector(-1, 0, 0), 1e-3f);
  HS_EXPECT_VEC(projections::inv_gnomonic(
                    math::Complex(0, -projections::STEREO_INF), 1.0f),
                math::Vector(0, 0, -1), 1e-3f);
  // A magnitude far past the sentinel must not square to infinity.
  HS_EXPECT_VEC(projections::inv_gnomonic(math::Complex(3e30f, 4e30f), 1.0f),
                math::Vector(0.6f, 0.0f, 0.8f), 1e-3f);
  // The sentinel test is radial: a diagonal point past the recognition radius
  // snaps back even though neither component reaches it alone.
  HS_EXPECT_VEC(projections::inv_gnomonic(math::Complex(4e3f, 4e3f), 1.0f),
                math::Vector(0.70710678f, 0.0f, 0.70710678f), 1e-3f);

  // Near-equator inputs get clamped to STEREO_INF
  math::Complex zEq = projections::gnomonic(math::Vector(1.0f, 1e-10f, 0.0f));
  HS_EXPECT_TRUE(std::abs(zEq.re) >= projections::STEREO_INF - 1.0f);

  // Below |v.y| ~2e-4 the inverse snaps to the equator; below ~1e-4 the
  // forward projection also clamps to STEREO_INF.
  for (float y : {2e-4f, 1e-5f, 1e-9f, 0.0f, -1e-9f, -1e-5f, -2e-4f}) {
    for (float theta = 0.0f; theta < 2.0f * math::PI_F; theta += 0.37f) {
      const math::Vector v =
          math::Vector(cosf(theta), y, sinf(theta)).normalized();
      const math::Vector back = projections::inv_gnomonic(
          projections::gnomonic(v), copysignf(1.0f, y));
      HS_EXPECT_VEC(back, v, 1e-3f);
    }
  }

  // The floored divisor keys on the sign bit, so -0.0f projects like the tiny
  // negatives it is the limit of, not like +0.0f.
  math::Complex z_neg_zero =
      projections::gnomonic(math::Vector(1.0f, -0.0f, 0.0f));
  math::Complex z_tiny_neg =
      projections::gnomonic(math::Vector(1.0f, -1e-12f, 0.0f));
  math::Complex z_pos_zero =
      projections::gnomonic(math::Vector(1.0f, 0.0f, 0.0f));
  HS_EXPECT_EQ(std::signbit(z_neg_zero.re), std::signbit(z_tiny_neg.re));
  HS_EXPECT_TRUE(std::signbit(z_neg_zero.re) != std::signbit(z_pos_zero.re));
}

// ============================================================================
// wrap_index (core/math/rotate.h) — ordinary samples and a half-step grid
// ============================================================================

/**
 * @brief Verifies wrap_index's ordinary samples and half-step grid: preserves
 *        in-range values, wraps at/above the period, and folds negatives.
 */
inline void test_wrap_index() {
  const int M = 288;

  HS_EXPECT_NEAR(wrap_index(0.0f, M), 0.0f, 1e-5f);
  HS_EXPECT_NEAR(wrap_index(0.5f, M), 0.5f, 1e-5f);
  HS_EXPECT_NEAR(wrap_index(287.9f, M), 287.9f, 1e-3f);

  HS_EXPECT_NEAR(wrap_index(static_cast<float>(M), M), 0.0f, 1e-5f);
  HS_EXPECT_NEAR(wrap_index(M + 1.5f, M), 1.5f, 1e-4f);

  // Negatives fold into [0, m): -0.5 -> 287.5.
  HS_EXPECT_NEAR(wrap_index(-0.5f, M), 287.5f, 1e-3f);
  HS_EXPECT_NEAR(wrap_index(-1.5f, M), 286.5f, 1e-3f);
  HS_EXPECT_NEAR(wrap_index(-static_cast<float>(M) + 0.25f, M), 0.25f, 1e-3f);

  for (int i = -3 * M; i <= 3 * M; ++i) {
    float w = wrap_index(i * 0.5f, M);
    HS_EXPECT_TRUE(w >= 0.0f && w < static_cast<float>(M));
  }
}

// ============================================================================
// Hash / value noise
// ============================================================================

/**
 * @brief Verifies hash01's range and seed independence.
 * @details The sorted-set check catches a seed that only permutes the lattice:
 * it passes pointwise inequality but reproduces the same multiset of values.
 */
inline void test_hash01() {
  for (uint32_t i = 0; i < 256; ++i) {
    float h = math::hash01(i, 0u);
    HS_EXPECT_GE(h, 0.0f);
    HS_EXPECT_LT(h, 1.0f);
  }
  int differing = 0;
  for (uint32_t i = 0; i < 32; ++i)
    if (math::hash01(i, 1u) != math::hash01(i, 2u))
      differing++;
  HS_EXPECT_GT(differing, 24);

  // Seeds select streams, not permutations: the value sets must differ.
  constexpr uint32_t N = 256;
  const uint32_t PAIRS[3][2] = {{0u, 1u}, {1u, 2u}, {7u, 8u}};
  for (const auto &pair : PAIRS) {
    float a[N], b[N];
    for (uint32_t i = 0; i < N; ++i) {
      a[i] = math::hash01(i, pair[0]);
      b[i] = math::hash01(i, pair[1]);
    }
    std::sort(a, a + N);
    std::sort(b, b + N);
    HS_EXPECT_TRUE(!std::equal(a, a + N, b));
  }
}

/**
 * @brief Verifies value noise hits lattice hashes at integers, stays in range,
 *        and is continuous — including across the x=0 cell boundary, where the
 *        negative-coordinate int cast could break adjacency.
 */
inline void test_value_noise() {
  // Integer coordinates sample the lattice hash exactly.
  HS_EXPECT_NEAR(math::value_noise_1d(3.0f, 5u), math::hash01(3u, 5u), 1e-6f);
  HS_EXPECT_NEAR(math::value_noise_1d(-2.0f, 5u),
                 math::hash01(static_cast<uint32_t>(-2), 5u), 1e-6f);

  for (float x : {-0x1p-24f, 0x1p-24f, 1.0f - 0x1p-24f, 1.0f + 0x1p-23f}) {
    for (float value :
         {math::value_noise_1d(x), math::value_noise_2d(x, 2889791.0f),
          math::value_noise_2d(2889791.0f, x)}) {
      HS_EXPECT_GE(value, 0.0f);
      HS_EXPECT_LT(value, 1.0f);
    }
  }

  // Range over positive and negative coordinates.
  for (int i = -50; i <= 50; ++i) {
    float x = i * 0.173f;
    float n = math::value_noise_1d(x, 9u);
    HS_EXPECT_GE(n, 0.0f);
    HS_EXPECT_LT(n, 1.0f);
    float n2 = math::value_noise_2d(x, x * 0.7f, 9u);
    HS_EXPECT_GE(n2, 0.0f);
    HS_EXPECT_LT(n2, 1.0f);
  }

  // Continuity: adjacent samples differ by a bounded step, including at 0.
  for (int i = -400; i < 400; ++i) {
    float x = i * 0.005f;
    HS_EXPECT_LT(std::fabs(math::value_noise_1d(x + 0.005f, 3u) -
                           math::value_noise_1d(x, 3u)),
                 0.05f);
    HS_EXPECT_LT(std::fabs(math::value_noise_2d(x + 0.005f, 0.4f, 3u) -
                           math::value_noise_2d(x, 0.4f, 3u)),
                 0.05f);
    HS_EXPECT_LT(std::fabs(math::value_noise_2d(0.4f, x + 0.005f, 3u) -
                           math::value_noise_2d(0.4f, x, 3u)),
                 0.05f);
  }

  // Not constant, and seeds decorrelate.
  HS_EXPECT_TRUE(
      math::value_noise_1d(0.5f, 0u) != math::value_noise_1d(7.5f, 0u) ||
      math::value_noise_1d(2.5f, 0u) != math::value_noise_1d(9.5f, 0u));
  HS_EXPECT_TRUE(math::value_noise_2d(0.5f, 0.5f, 1u) !=
                 math::value_noise_2d(0.5f, 0.5f, 2u));
}

// ============================================================================
// Lenses
// ============================================================================

/**
 * @brief The twist lens preserves colatitude and maps longitude by the
 * selected warp.
 */
inline void test_twist_lens() {
  for (const float distribution :
       {0.0f, 1e-7f, 1e-4f, 0.25f, lenses::TWIST_DISTRIBUTION, 1.0f}) {
    for (const float total_angle :
         {-96.0f, -math::TWO_PI_F, 0.0f, math::TWO_PI_F, 96.0f}) {
      const auto profile =
          lenses::prepare_twist_profile(total_angle, distribution);
      for (const float height :
           {-1.0f, -0.99999f, -0.5f, 0.0f, 0.5f, 0.99999f, 1.0f}) {
        const double angle =
            twist_reference_angle(total_angle, distribution, height);
        HS_EXPECT_NEAR(lenses::twist_angle(height, profile), angle, 6e-4);
        const float radius = sqrtf(std::max(0.0f, 1.0f - height * height));
        const math::Vector input(radius * 0.6f, height, radius * 0.8f);
        const auto output =
            lenses::twist_lens(input, total_angle, distribution);
        HS_EXPECT_TRUE(std::isfinite(output.x));
        HS_EXPECT_TRUE(std::isfinite(output.y));
        HS_EXPECT_TRUE(std::isfinite(output.z));
        HS_EXPECT_NEAR(output.x, input.x * cos(angle) - input.z * sin(angle),
                       2.5e-3);
        HS_EXPECT_EQ(output.y, input.y);
        HS_EXPECT_NEAR(output.z, input.x * sin(angle) + input.z * cos(angle),
                       2.5e-3);
      }
      const float north = lenses::twist_angle(1.0f, profile);
      const float south = lenses::twist_angle(-1.0f, profile);
      HS_EXPECT_NEAR(north, 0.5 * total_angle, 8e-6);
      HS_EXPECT_NEAR(south, -0.5 * total_angle, 8e-6);
      HS_EXPECT_NEAR((north - south) / math::TWO_PI_F,
                     total_angle / math::TWO_PI_F, 3e-6);
      HS_EXPECT_EQ(lenses::twist_angle(0.0f, profile), 0.0f);
    }
  }
  const math::Vector INPUT(0.6f, 0.5f, 0.6244998f);
  const auto output = lenses::twist_lens(INPUT);
  const double angle = twist_reference_angle(
      lenses::TWIST_ANGLE, lenses::TWIST_DISTRIBUTION, INPUT.y);
  HS_EXPECT_NEAR(output.x, INPUT.x * cos(angle) - INPUT.z * sin(angle), 2e-3);
  HS_EXPECT_NEAR(output.z, INPUT.x * sin(angle) + INPUT.z * cos(angle), 2e-3);
  const auto linear = lenses::prepare_twist_profile(math::TWO_PI_F, 0.0f);
  const auto distributed = lenses::prepare_twist_profile(math::TWO_PI_F, 1.0f);
  HS_EXPECT_NEAR(lenses::twist_angle(0.5f, linear), 0.25 * math::TWO_PI_F,
                 1e-6);
  HS_EXPECT_LT(lenses::twist_angle(0.5f, distributed),
               0.5f * lenses::twist_angle(0.5f, linear));
  HS_EXPECT_NEAR(lenses::twist_angle(1.0f, lenses::prepare_twist_profile()),
                 0.5f * lenses::TWIST_ANGLE, 1e-6);
}

/** @brief Lookup twist angles preserve winding while redistributing interior spacing. */
inline void test_twist_lens_lookup_error() {
  // The volatile function pointer forces the constexpr builder to run here.
  auto *volatile build_mantissa = &lenses::TwistTable::make_log_mantissa;
  const auto mantissa = build_mantissa();
  for (size_t index = 0; index < mantissa.size(); ++index)
    HS_EXPECT_NEAR(mantissa[index], std::log(1.0 + index / 128.0), 4e-8);
  double max_error = 0.0;
  for (int distribution_step = 0; distribution_step <= 64;
       ++distribution_step) {
    const float distribution = distribution_step / 64.0f;
    const auto profile = lenses::prepare_twist_profile(96.0f, distribution);
    const auto reverse = lenses::prepare_twist_profile(-96.0f, distribution);
    float previous = 0.0f;
    for (int height_step = 0; height_step <= 4096; ++height_step) {
      const float height = height_step / 4096.0f;
      const double expected = twist_reference_angle(96.0, distribution, height);
      const float actual = lenses::twist_angle(height, profile);
      max_error = std::max(max_error, fabs(actual - expected));
      HS_EXPECT_TRUE(std::isfinite(actual));
      HS_EXPECT_GE(actual, previous);
      HS_EXPECT_EQ(lenses::twist_angle(-height, profile), -actual);
      HS_EXPECT_EQ(lenses::twist_angle(height, reverse), -actual);
      previous = actual;
    }
    HS_EXPECT_NEAR(lenses::twist_angle(1.0f, profile), 48.0f, 8e-6);
    HS_EXPECT_NEAR(lenses::twist_angle(-1.0f, profile), -48.0f, 8e-6);
  }
  HS_EXPECT_LE(max_error, 6e-4);
  for (int exponent = 0; exponent <= 10; ++exponent) {
    const double power = static_cast<double>(uint32_t{1} << exponent);
    const float boundary =
        exponent == 0 ? 0.25f
                      : static_cast<float>((power - 1.0) / (power + 1.0));
    for (const float offset : {-1e-6f, 0.0f, 1e-6f}) {
      const float x = boundary + offset;
      if (x > lenses::TWIST_PROFILE_MAX)
        continue;
      HS_EXPECT_NEAR(lenses::twist_atanh(x), atanh(static_cast<double>(x)),
                     5e-6);
    }
    HS_EXPECT_NEAR(lenses::twist_atanh(boundary - 1e-7f),
                   lenses::twist_atanh(boundary + 1e-7f), 2e-4);
  }
}

/**
 * @brief Invokes @p visit with each direction of a latitude-longitude grid
 *        covering the sphere, poles included.
 * @param visit Callable taking one unit Vector.
 */
template <typename Visit> inline void for_each_sphere_direction(Visit visit) {
  constexpr int LATITUDE_STEPS = 8;
  constexpr int LONGITUDE_STEPS = 29;
  for (int latitude_step = -LATITUDE_STEPS; latitude_step <= LATITUDE_STEPS;
       ++latitude_step) {
    const float latitude = latitude_step * (0.5f * math::PI_F /
                                            static_cast<float>(LATITUDE_STEPS));
    for (int longitude_step = 0; longitude_step < LONGITUDE_STEPS;
         ++longitude_step) {
      const float longitude =
          longitude_step *
          (math::TWO_PI_F / static_cast<float>(LONGITUDE_STEPS));
      visit(latitude_direction(latitude, longitude));
    }
  }
}

/** @brief The glitch lens doubles latitude and stays smooth at its equatorial fold. */
inline void test_glitch_lens_doubles_latitude_and_stays_smooth_at_fold() {
  for (float polar : {0.4f, 0.9f, 2.0f}) {
    for (float azimuth : {-2.1f, -0.4f, 0.7f, 1.8f}) {
      const math::Vector input(sinf(polar) * cosf(azimuth), cosf(polar),
                               sinf(polar) * sinf(azimuth));
      const math::Vector mapped = lenses::glitch_lens(input);
      HS_EXPECT_VEC(mapped,
                    math::Vector(sinf(2 * polar) * cosf(3 * azimuth),
                                 cosf(2 * polar),
                                 sinf(2 * polar) * sinf(3 * azimuth)),
                    2e-6f);
    }
  }
  const math::Vector dirs[] = {math::Vector(1, 0, 0),
                               math::Vector(0, 0, 1),
                               math::Vector(-1, 0, 0),
                               math::Vector(0, 0, -1),
                               math::Vector(1, 1, 1).normalized(),
                               math::Vector(-1, 2, -3).normalized(),
                               math::Vector(3, -1, 2).normalized(),
                               math::Vector(0.2f, -0.9f, 0.4f).normalized(),
                               math::Vector(-0.7f, 0.1f, 0.7f).normalized()};
  for (const math::Vector &v : dirs) {
    HS_EXPECT_NEAR(lenses::glitch_lens(v).length(), 1.0f, 1e-3f);
  }

  const math::Vector equator_x = lenses::glitch_lens(math::Vector(1, 0, 0));
  HS_EXPECT_VEC(equator_x, math::Vector(0, -1, 0), 1e-6f);

  const math::Vector north = lenses::glitch_lens(math::Vector(0, 1, 0));
  HS_EXPECT_NEAR(north.y, 1.0f, 1e-6f);
  const math::Vector south = lenses::glitch_lens(math::Vector(0, -1, 0));
  HS_EXPECT_NEAR(south.y, 1.0f, 1e-6f);

  constexpr float EPSILON = 1e-4f;
  const float radial = sqrtf(1.0f - EPSILON * EPSILON);
  const math::Vector center =
      lenses::glitch_lens(math::Vector(0.8f, 0.0f, 0.6f));
  const math::Vector above =
      lenses::glitch_lens(math::Vector(0.8f * radial, EPSILON, 0.6f * radial));
  const math::Vector below =
      lenses::glitch_lens(math::Vector(0.8f * radial, -EPSILON, 0.6f * radial));
  const math::Vector forward = above - center;
  const math::Vector backward = center - below;
  HS_EXPECT_VEC(forward, backward, 1e-6f);
}

/** @brief Azimuthal kaleidoscope sectors fold onto the same spherical wedge. */
inline void test_kaleidoscope_lens() {
  for_each_sphere_direction([](const math::Vector &input) {
    const math::Vector folded = lenses::kaleidoscope_lens(input);
    HS_EXPECT_GE(folded.z, -1e-6f);
    HS_EXPECT_GE(folded.x - 1.7320508075688772f * folded.z, -1e-6f);
    HS_EXPECT_NEAR(folded.y, input.y, 1e-6f);
    HS_EXPECT_NEAR(folded.magnitude(), input.magnitude(), 1e-5f);
    HS_EXPECT_VEC(lenses::kaleidoscope_lens(folded), folded, 1e-6f);
  });
}

/**
 * @brief Checks a chamber fold over a whole-sphere direction grid: the result
 *        satisfies every mirror half-space, the fold preserves length, and a
 *        direction already inside is a fixed point.
 * @param mirrors Inward unit normals bounding the chamber.
 * @param fold Chamber fold under test.
 * @details The half-space checks use the same mirror table as the fold; they
 * check conformance to that table rather than its intended chamber geometry.
 */
template <typename Fold>
inline void expect_chamber_fold(const std::array<math::Vector, 3> &mirrors,
                                Fold fold) {
  constexpr float WALL_TOLERANCE = 1e-5f;
  for (const math::Vector &normal : mirrors)
    HS_EXPECT_NEAR(normal.magnitude(), 1.0f, 1e-6f);
  for_each_sphere_direction([&](const math::Vector &input) {
    const math::Vector folded = fold(input);
    for (const math::Vector &normal : mirrors)
      HS_EXPECT_GE(math::dot(folded, normal), -WALL_TOLERANCE);
    HS_EXPECT_NEAR(folded.magnitude(), input.magnitude(), 1e-4f);
    HS_EXPECT_VEC(fold(folded), folded, 1e-6f);
  });
}

/**
 * @brief Sweeps the lens catalog's reflection-group tables through the generic
 *        fold, plus the dodecahedral specialization.
 */
inline void test_polyhedral_kaleidoscope_chambers() {
  constexpr int ORDERS[][3] = {{3, 3, 2}, {4, 3, 2}, {5, 3, 2}, {2, 3, 2},
                               {2, 4, 2}, {2, 5, 2}, {2, 6, 2}, {2, 8, 2}};
  static_assert(std::size(ORDERS) == MIRROR_SETS.size());
  for (size_t index = 0; index < MIRROR_SETS.size(); ++index) {
    HS_CONTEXT("chamber", index);
    const auto &mirrors = MIRROR_SETS[index];
    for (int pair = 0; pair < 3; ++pair) {
      constexpr int FIRST[] = {0, 1, 0};
      constexpr int SECOND[] = {1, 2, 2};
      HS_EXPECT_NEAR(math::dot(mirrors[FIRST[pair]], mirrors[SECOND[pair]]),
                     -std::cos(std::acos(-1.0) / ORDERS[index][pair]), 1e-6);
    }
    expect_chamber_fold(mirrors, [&mirrors](const math::Vector &v) {
      return lenses::polyhedral_kaleidoscope_lens(v, mirrors);
    });
  }
  expect_chamber_fold(lenses::DODECAHEDRAL_MIRRORS, [](const math::Vector &v) {
    return lenses::dodecahedral_kaleidoscope_lens(v);
  });
}

/** @brief Generated group transforms preserve lengths and mirror transitions. */
inline void test_dodecahedral_group_generation() {
  namespace table = lenses::DodecahedralTable;
  const auto GROUP =
      lenses::ReflectionGroup::make_group(lenses::DODECAHEDRAL_MIRRORS);
  HS_EXPECT_EQ(GROUP.count, 120);

  for (int index = 0; index < GROUP.count; ++index) {
    HS_CONTEXT("group", index);
    const auto &matrix = GROUP.values[index];
    const auto &transitions = table::TRANSITIONS[index];
    for (const math::Vector input :
         {math::Vector(1, 0, 0), math::Vector(0, 1, 0), math::Vector(0, 0, 1),
          math::Vector(.3f, -.7f, .2f)}) {
      const auto output = apply_matrix(matrix, input);
      HS_EXPECT_NEAR(output.magnitude(), input.magnitude(), 1e-5f);
      HS_EXPECT_VEC(apply_matrix(table::GROUP.values[index], input), output,
                    1e-6f);
      for (int mirror = 0; mirror < 3; ++mirror) {
        const auto normal = lenses::DODECAHEDRAL_MIRRORS[mirror];
        const auto expected =
            output - normal * (2.0f * math::dot(output, normal));
        HS_EXPECT_LT(transitions[mirror], GROUP.count);
        if (transitions[mirror] < GROUP.count)
          HS_EXPECT_VEC(apply_matrix(GROUP.values[transitions[mirror]], input),
                        expected, 1e-5f);
      }
    }
    for (int previous = 0; previous < index; ++previous)
      HS_EXPECT_FALSE(
          lenses::ReflectionGroup::same(matrix, GROUP.values[previous]));
  }
}

/** @brief Generated cube classifiers reproduce ordered reflection folds. */
inline void test_dodecahedral_classifier_generation() {
  namespace table = lenses::DodecahedralTable;
  constexpr int N = table::FACE_STEPS;
  std::array<uint8_t, 6 * N * N> unpacked;
  unpacked.fill(255);
  table::unpack_faces(unpacked);
  for (int face = 0; face < 6; ++face)
    for (int y = 0; y < N; ++y) {
      const auto row = table::make_row(face, y);
      for (int x = 0; x < N; ++x) {
        HS_CONTEXT("cube cell", face * N * N + y * N + x);
        const float u = (x + .5f) * (2.0f / N) - 1.0f;
        const float v = (y + .5f) * (2.0f / N) - 1.0f;
        const auto input = cube_face_reference(face, u, v);
        const auto expected = lenses::polyhedral_kaleidoscope_lens(
            input, lenses::DODECAHEDRAL_MIRRORS);
        HS_EXPECT_LT(row[x], table::GROUP.count);
        HS_EXPECT_EQ(row[x], table::FACES[face][y * N + x]);
        HS_EXPECT_EQ(unpacked[face * N * N + y * N + x], row[x]);
        HS_EXPECT_EQ(table::face_classifier(face, y * N + x), row[x]);
        if (row[x] < table::GROUP.count) {
          const auto &matrix = table::GROUP.values[row[x]];
          const math::Vector actual = apply_matrix(matrix, input);
          HS_EXPECT_VEC(actual, expected, 1e-5f);
        }
      }
    }
}

/** @brief Runtime cube-face maps and runs reproduce canonical classifiers. */
inline void test_dodecahedral_classifier_run_generation() {
  namespace table = lenses::DodecahedralTable;
  const auto verify = []<int Face>() {
    using Cells = decltype(table::make_face<Face>());
    using Runs = decltype(table::make_face_runs<Face>());
    Cells (*volatile make_cells)() = table::make_face<Face>;
    Runs (*volatile make_runs)() = table::make_face_runs<Face>;
    const auto cells = make_cells();
    const auto runs = make_runs();
    size_t offset = 0;
    uint8_t previous_value = 255, previous_count = 255;
    for (const auto run : runs) {
      HS_CONTEXT("cube face", Face);
      HS_CONTEXT("run offset", offset);
      HS_EXPECT_GT(run.count, 0);
      HS_EXPECT_LT(run.value, table::GROUP.count);
      if (run.value == previous_value)
        HS_EXPECT_EQ(previous_count, 255);
      HS_EXPECT_LE(offset + run.count,
                   size_t(table::FACE_STEPS * table::FACE_STEPS));
      for (int cell = 0; cell < run.count; ++cell, ++offset)
        if (offset < cells.size()) {
          HS_EXPECT_EQ(cells[offset], table::FACES[Face][offset]);
          HS_EXPECT_EQ(run.value, cells[offset]);
        }
      previous_value = run.value;
      previous_count = run.count;
    }
    HS_EXPECT_EQ(offset, size_t(table::FACE_STEPS * table::FACE_STEPS));
  };
  verify.template operator()<0>();
  verify.template operator()<1>();
  verify.template operator()<2>();
  verify.template operator()<3>();
  verify.template operator()<4>();
  verify.template operator()<5>();
}

/**
 * @brief The specialized dodecahedral fold agrees with generic mirror
 * folding.
 */
inline void test_dodecahedral_kaleidoscope_specialization() {
  for_each_sphere_direction([](const math::Vector &input) {
    const math::Vector generic = lenses::polyhedral_kaleidoscope_lens(
        input, lenses::DODECAHEDRAL_MIRRORS);
    const math::Vector specialized =
        lenses::dodecahedral_kaleidoscope_lens(input);
    HS_EXPECT_VEC(specialized, generic, 1e-5f);
  });
}

/** @brief The tetrahedral chamber shortcut matches the composed priority folds. */
inline void test_tetrahedral_after_dodecahedral() {
  for (int y = -4; y <= 32; ++y)
    for (const float X : {-1.0f, -0.5f, 0.0f, 0.5f, 1.0f, 4.0f, 16.0f})
      for (const float Z : {-1.0f, -0.5f, 0.0f, 0.5f, 1.0f, 4.0f, 16.0f}) {
        const math::Vector input =
            math::Vector(X, float(y), Z) * lenses::POLYHEDRAL_MIRROR_EPS;
        bool inside = true;
        for (const auto &normal : lenses::DODECAHEDRAL_MIRRORS)
          inside &= math::dot(input, normal) >= -lenses::POLYHEDRAL_MIRROR_EPS;
        if (!inside)
          continue;
        const math::Vector expected = lenses::polyhedral_kaleidoscope_lens(
            input, lenses::TETRAHEDRAL_MIRRORS);
        const math::Vector actual =
            lenses::tetrahedral_from_dodecahedral_chamber(input);
        HS_EXPECT_EQ(actual.x, expected.x);
        HS_EXPECT_EQ(actual.y, expected.y);
        HS_EXPECT_EQ(actual.z, expected.z);
      }
  hs::Pcg32 rng(20261030u);
  for (int group = 0; group < 2; ++group) {
    const auto &mirrors =
        group == 0 ? lenses::TETRAHEDRAL_MIRRORS : lenses::DODECAHEDRAL_MIRRORS;
    const auto verify = [&](math::Vector input) {
      input = input / input.magnitude();
      input = lenses::dodecahedral_kaleidoscope_lens(input);
      const math::Vector expected = lenses::polyhedral_kaleidoscope_lens(
          input, lenses::TETRAHEDRAL_MIRRORS);
      const math::Vector actual =
          lenses::tetrahedral_from_dodecahedral_chamber(input);
      HS_EXPECT_EQ(actual.x, expected.x);
      HS_EXPECT_EQ(actual.y, expected.y);
      HS_EXPECT_EQ(actual.z, expected.z);
      HS_EXPECT_NEAR(actual.magnitude(), input.magnitude(), 1e-4f);
      for (const math::Vector &normal : lenses::TETRAHEDRAL_MIRRORS)
        HS_EXPECT_GE(math::dot(actual, normal), -1e-5f);
    };
    for (int sample = 0; sample < 8192; ++sample) {
      const math::Vector input = rand_cube_vector(rng);
      verify(input);
    }
    std::vector<math::Vector> roots(mirrors.begin(), mirrors.end());
    for (size_t index = 0; index < roots.size(); ++index) {
      for (const math::Vector &normal : mirrors) {
        const math::Vector reflected =
            roots[index] - normal * (2.0f * math::dot(roots[index], normal));
        bool found = false;
        for (const math::Vector &root : roots)
          found |= (reflected - root).magnitude() < 1e-5f;
        if (!found) {
          HS_EXPECT_LT(roots.size(), size_t(30));
          if (roots.size() >= 30)
            return;
          roots.push_back(reflected);
        }
      }
    }
    HS_EXPECT_EQ(roots.size(), group == 0 ? size_t(12) : size_t(30));
    for (const math::Vector &normal : roots) {
      math::Vector tangent = math::cross(
          normal, std::abs(normal.x) < 0.5f ? math::Vector(1.0f, 0.0f, 0.0f)
                                            : math::Vector(0.0f, 1.0f, 0.0f));
      tangent = tangent / tangent.magnitude();
      const math::Vector bitangent = math::cross(normal, tangent);
      for (int angle = 0; angle < 64; ++angle) {
        const float phase = angle * (2.0f * math::PI_F / 64.0f);
        const math::Vector on_wall =
            tangent * std::cos(phase) + bitangent * std::sin(phase);
        for (const float offset :
             {-4e-6f, -2e-6f, -1.001e-6f, -1e-6f, -0.999e-6f, -1e-7f, 0.0f,
              1e-7f, 0.999e-6f, 1e-6f, 1.001e-6f, 2e-6f, 4e-6f})
          verify(on_wall + normal * offset);
      }
    }
    for (const math::Vector &first : roots)
      for (const math::Vector &second : roots) {
        const math::Vector intersection = math::cross(first, second);
        if (intersection.magnitude() > 1e-5f) {
          verify(intersection);
          verify(intersection * -1.0f);
        }
      }
  }
}

// ============================================================================
// 4D linear algebra
// ============================================================================

/** @brief The six coordinate planes a 4D orientation composes from. */
constexpr std::array<std::array<int, 2>, 6> PLANE_AXES = {
    {{{0, 1}}, {{0, 2}}, {{0, 3}}, {{1, 2}}, {{1, 3}}, {{2, 3}}}};

/**
 * @brief Slack allowed on a single plane rotation's unit properties.
 */
constexpr float PLANE_ROTATION_TOLERANCE = 1e-6f;

/**
 * @brief Slack allowed after all six planes have been composed.
 */
constexpr float COMPOSED_ROTATION_TOLERANCE = 4e-6f;

/**
 * @brief Squared length of a Vec4.
 * @param v Vector to measure.
 * @return The sum of squared components.
 */
inline float vec4_norm_squared(const math::Vec4 &v) {
  return v[0] * v[0] + v[1] * v[1] + v[2] * v[2] + v[3] * v[3];
}

/**
 * @brief Dot product of two rows of a Mat4.
 * @param matrix Matrix to read.
 * @param i First row index.
 * @param j Second row index.
 * @return The dot product of rows i and j.
 */
inline float mat4_row_dot(const math::Mat4 &matrix, int i, int j) {
  float sum = 0.0f;
  for (int column = 0; column < math::VEC4_DIMENSIONS; ++column)
    sum += matrix.m[i][column] * matrix.m[j][column];
  return sum;
}

/**
 * @brief Draws a Vec4 with components in [-2, 2).
 * @param rng Generator supplying the components.
 * @return The sampled vector.
 */
inline math::Vec4 rand_vec4(hs::Pcg32 &rng) {
  math::Vec4 v{};
  for (int i = 0; i < math::VEC4_DIMENSIONS; ++i)
    v[i] = rand_uniform(rng, -2.0f, 2.0f);
  return v;
}

/**
 * @brief Pins Mat4::identity() and the row-major reading of Mat4::apply().
 */
inline void test_mat4_identity_and_apply() {
  const math::Mat4 ID = math::Mat4::identity();
  for (int row = 0; row < math::VEC4_DIMENSIONS; ++row)
    for (int column = 0; column < math::VEC4_DIMENSIONS; ++column)
      HS_EXPECT_EQ(ID.m[row][column], row == column ? 1.0f : 0.0f);

  const math::Vec4 V{{1.0f, -2.0f, 3.5f, 0.25f}};
  const math::Vec4 unchanged = ID.apply(V);
  for (int i = 0; i < math::VEC4_DIMENSIONS; ++i)
    HS_EXPECT_EQ(unchanged[i], V[i]);

  // An asymmetric matrix pins the row-major reading.
  math::Mat4 ramp{};
  for (int row = 0; row < math::VEC4_DIMENSIONS; ++row)
    for (int column = 0; column < math::VEC4_DIMENSIONS; ++column)
      ramp.m[row][column] =
          static_cast<float>(row * math::VEC4_DIMENSIONS + column);
  const math::Vec4 mapped = ramp.apply(V);
  for (int row = 0; row < math::VEC4_DIMENSIONS; ++row) {
    float expected = 0.0f;
    for (int column = 0; column < math::VEC4_DIMENSIONS; ++column)
      expected += ramp.m[row][column] * V[column];
    HS_EXPECT_NEAR(mapped[row], expected, 1e-5f);
  }
}

/**
 * @brief Requires one plane rotation to be an isometry with orthonormal rows
 *        that leaves the two coordinates outside its plane untouched.
 * @param a First plane axis.
 * @param b Second plane axis.
 * @param angle Rotation angle in radians.
 * @param rng Generator supplying the sample points.
 */
inline void expect_plane_rotation_isometry(int a, int b, float angle,
                                           hs::Pcg32 &rng) {
  HS_CONTEXT(__func__, a, b);
  math::Mat4 rotation = math::Mat4::identity();
  math::rotate_plane(rotation, a, b, angle);

  for (int sample = 0; sample < 8; ++sample) {
    const math::Vec4 v = rand_vec4(rng);
    const math::Vec4 rotated = rotation.apply(v);
    HS_EXPECT_NEAR(vec4_norm_squared(rotated), vec4_norm_squared(v),
                   PLANE_ROTATION_TOLERANCE * vec4_norm_squared(v));
    // The rows outside the plane are still identity rows, so those two
    // coordinates survive bit for bit, not merely within tolerance.
    for (int i = 0; i < math::VEC4_DIMENSIONS; ++i)
      if (i != a && i != b)
        HS_EXPECT_EQ(rotated[i], v[i]);
  }

  for (int i = 0; i < math::VEC4_DIMENSIONS; ++i) {
    HS_EXPECT_NEAR(mat4_row_dot(rotation, i, i), 1.0f,
                   PLANE_ROTATION_TOLERANCE);
    for (int j = i + 1; j < math::VEC4_DIMENSIONS; ++j)
      HS_EXPECT_NEAR(mat4_row_dot(rotation, i, j), 0.0f,
                     PLANE_ROTATION_TOLERANCE);
  }
}

/**
 * @brief Sweeps every coordinate plane over a full turn of angles through the
 *        isometry properties.
 */
inline void test_rotate_plane_isometry() {
  hs::Pcg32 rng(20260825u);
  constexpr int ANGLE_STEPS = 12;
  for (const std::array<int, 2> &plane : PLANE_AXES)
    for (int step = 0; step < ANGLE_STEPS; ++step) {
      const float angle =
          -math::PI_F + (step * 2.0f * math::PI_F) / ANGLE_STEPS;
      expect_plane_rotation_isometry(plane[0], plane[1], angle, rng);
    }
}

/**
 * @brief Requires a quarter turn to carry the plane's first axis onto its
 *        second.
 */
inline void test_rotate_plane_quarter_turn() {
  for (const std::array<int, 2> &plane : PLANE_AXES) {
    HS_CONTEXT(__func__, plane[0], plane[1]);
    math::Mat4 rotation = math::Mat4::identity();
    math::rotate_plane(rotation, plane[0], plane[1], math::PI_F * 0.5f);
    math::Vec4 first_axis{};
    first_axis[plane[0]] = 1.0f;
    const math::Vec4 image = rotation.apply(first_axis);
    HS_EXPECT_NEAR(image[plane[0]], 0.0f, PLANE_ROTATION_TOLERANCE);
    HS_EXPECT_NEAR(image[plane[1]], 1.0f, PLANE_ROTATION_TOLERANCE);
  }
}

/**
 * @brief Requires +angle followed by -angle in the same plane to return the
 *        identity.
 */
inline void test_rotate_plane_inverse_composition() {
  for (const std::array<int, 2> &plane : PLANE_AXES)
    for (int step = 0; step < 8; ++step) {
      const float angle = 0.1f + step * 0.37f;
      HS_CONTEXT(__func__, plane[0], plane[1]);
      math::Mat4 rotation = math::Mat4::identity();
      math::rotate_plane(rotation, plane[0], plane[1], angle);
      math::rotate_plane(rotation, plane[0], plane[1], -angle);
      for (int row = 0; row < math::VEC4_DIMENSIONS; ++row)
        for (int column = 0; column < math::VEC4_DIMENSIONS; ++column)
          HS_EXPECT_NEAR(rotation.m[row][column], row == column ? 1.0f : 0.0f,
                         PLANE_ROTATION_TOLERANCE);
    }
}

/**
 * @brief Successive 4D plane rotations compose in the pinned application
 * order.
 */
inline void test_rotate_plane_composition_order() {
  math::Mat4 rotation = math::Mat4::identity();
  math::rotate_plane(rotation, 0, 1, math::PI_F * 0.5f);
  math::rotate_plane(rotation, 1, 2, math::PI_F * 0.5f);
  const math::Vec4 image = rotation.apply(math::Vec4{{1.0f, 0.0f, 0.0f, 0.0f}});
  for (int axis = 0; axis < math::VEC4_DIMENSIONS; ++axis)
    HS_EXPECT_NEAR(image[axis], axis == 2 ? 1.0f : 0.0f,
                   PLANE_ROTATION_TOLERANCE);
}

/**
 * @brief Requires a six-plane composition to stay an isometry with orthonormal
 *        rows.
 */
inline void test_rotate_plane_composition_stays_isometric() {
  math::Mat4 orientation = math::Mat4::identity();
  float phase = 0.37f;
  for (const std::array<int, 2> &plane : PLANE_AXES) {
    math::rotate_plane(orientation, plane[0], plane[1], phase);
    phase += 0.61f;
  }

  hs::Pcg32 rng(20260826u);
  for (int sample = 0; sample < 32; ++sample) {
    const math::Vec4 v = rand_vec4(rng);
    const math::Vec4 rotated = orientation.apply(v);
    HS_EXPECT_NEAR(vec4_norm_squared(rotated), vec4_norm_squared(v),
                   COMPOSED_ROTATION_TOLERANCE * vec4_norm_squared(v));
  }

  for (int i = 0; i < math::VEC4_DIMENSIONS; ++i) {
    HS_EXPECT_NEAR(mat4_row_dot(orientation, i, i), 1.0f,
                   COMPOSED_ROTATION_TOLERANCE);
    for (int j = i + 1; j < math::VEC4_DIMENSIONS; ++j)
      HS_EXPECT_NEAR(mat4_row_dot(orientation, i, j), 0.0f,
                     COMPOSED_ROTATION_TOLERANCE);
  }
}

// ============================================================================
// Runner
// ============================================================================

/**
 * @brief Runs every 3dmath test case.
 * @return Accumulated failure count (0 on success).
 */
inline int run_3dmath_tests() {
  hs_test::ModuleFixture fixture("3dmath");

  HS_RUN(test_constants);
  HS_RUN(test_projection_pattern_bounds);
  HS_RUN(test_cubic_kernel_and_smooth_ramp);
  HS_RUN(test_quintic_kernel);
  HS_RUN(test_underpass_alpha_fades_edge_tail);
  HS_RUN(test_unit_cup_and_bell);
  HS_RUN(test_hash01);
  HS_RUN(test_value_noise);
  HS_RUN(test_twist_lens);
  HS_RUN(test_twist_lens_lookup_error);
  HS_RUN(test_glitch_lens_doubles_latitude_and_stays_smooth_at_fold);
  HS_RUN(test_kaleidoscope_lens);
  HS_RUN(test_polyhedral_kaleidoscope_chambers);
  HS_RUN(test_dodecahedral_kaleidoscope_specialization);
  HS_RUN(test_dodecahedral_group_generation);
  HS_RUN(test_dodecahedral_classifier_generation);
  HS_RUN(test_dodecahedral_classifier_run_generation);
  HS_RUN(test_tetrahedral_after_dodecahedral);

  HS_RUN(test_fast_atan2);
  HS_RUN(test_half_turns);
  HS_RUN(test_diamond_angle);
  HS_RUN(test_fast_reciprocal);
  HS_RUN(test_fast_rsqrt);
  HS_RUN(test_constexpr_sin);
  HS_RUN(test_constexpr_sqrt);
  HS_RUN(test_fast_acos);
  HS_RUN(test_fast_sinf_cosf);
  HS_RUN(test_fast_sincosf_0_pi);
  HS_RUN(test_poly_sincosf_0_pi);
  HS_RUN(test_fast_cbrt);
  HS_RUN(test_precise_atan2);
  HS_RUN(test_fast_cbrt3);
  HS_RUN(test_fast_cbrt6);
  HS_RUN(test_fast_expf);

  HS_RUN(test_vector_construction);
  HS_RUN(test_vector_spherical_construction);
  HS_RUN(test_vector_equality);
  HS_RUN(test_vector_arithmetic);
  HS_RUN(test_vector_length);
  HS_RUN(test_vector_normalize);
  HS_RUN(test_snorm3_roundtrip_bound);

  HS_RUN(test_dot_cross);
  HS_RUN(test_distance);
  HS_RUN(test_angle_between_vectors);

  HS_RUN(test_spherical);

  HS_RUN(test_quaternion_construction);
  HS_RUN(test_quaternion_arithmetic);
  HS_RUN(test_quaternion_magnitude);
  HS_RUN(test_quaternion_conjugate_inverse);
  HS_RUN(test_quaternion_normalize);
  HS_RUN(test_quaternion_multiplication);
  HS_RUN(test_quaternion_equality);
  HS_RUN(test_dot_quaternion);

  HS_RUN(test_make_rotation_axis_angle);
  HS_RUN(test_least_parallel_axis);
  HS_RUN(test_make_rotation_from_to);
  HS_RUN(test_quaternion_from_basis);
  HS_RUN(test_rotate);
  HS_RUN(test_rotation_matrix_matches_rotate);
  HS_RUN(test_rotation_between_orientations);

  HS_RUN(test_vector_slerp);
  HS_RUN(test_vector_nlerp_unit);
  HS_RUN(test_quaternion_slerp);
  HS_RUN(test_scaled_rotation_delta);
  HS_RUN(test_absorb_rotation_delta);

  HS_RUN(test_stereo_roundtrip);
  HS_RUN(test_cube_grid_projection);
  HS_RUN(test_complex_arithmetic);
  HS_RUN(test_complex_principal_root_extremes);
  HS_RUN(test_complex_hyperbolic_extremes);
  HS_RUN(test_project_div_conventions);
  HS_RUN(test_mobius_params_accessors);
  HS_RUN(test_mobius_transform);
  HS_RUN(test_gnomonic_roundtrip);

  HS_RUN(test_wrap_index);

  HS_RUN(test_mat4_identity_and_apply);
  HS_RUN(test_rotate_plane_isometry);
  HS_RUN(test_rotate_plane_quarter_turn);
  HS_RUN(test_rotate_plane_inverse_composition);
  HS_RUN(test_rotate_plane_composition_order);
  HS_RUN(test_rotate_plane_composition_stays_isometric);

  return fixture.result();
}

} // namespace math3d_tests
} // namespace hs_test
