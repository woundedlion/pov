/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file fast_math.h @brief Scalar exp, trig and root approximations, and Cartesian-to-spherical conversion. */

#include <cstring>
#include <limits>
#include "core/math/vector.h"

namespace math {

/** @brief Absolute angular error bound in radians for unit-length inputs. */
inline constexpr double FAST_ATAN2_MAX_ERROR = 5e-3;

/**
 * @brief Fast atan2 using the 0.273-Hastings polynomial.
 * @param y Y (numerator) coordinate.
 * @param x X (denominator) coordinate.
 * @return The angle in radians in [-π, π]. Matches std::atan2 except at
 * negative zero: `-0.0f < 0.0f` is false, so `x<0, y==-0.0f` returns +π where
 * std::atan2 gives -π; -π is reached only for strictly negative y.
 * At the origin it returns π/2.
 * @details Peak abs error ~0.0038 rad (~0.22°). The origin nudge is added to
 * |y| unconditionally, so at tiny |(x, y)| the result is not scale-invariant
 * and the error grows toward a full quadrant.
 */
__attribute__((always_inline)) inline float fast_atan2(float y, float x) {
  // +1e-10f keeps abs_y strictly positive so the (0,0) origin stays finite.
  float abs_y = std::abs(y) + 1e-10f;
  float abs_x = std::abs(x);
  float r, angle;

  if (abs_x < abs_y) {
    r = abs_x / abs_y;
    angle = 1.57079633f - r * (0.78539816f + 0.273f * (1.0f - r));
  } else {
    r = abs_y / abs_x;
    angle = r * (0.78539816f + 0.273f * (1.0f - r));
  }

  if (x < 0.0f)
    angle = 3.14159265f - angle;
  if (y < 0.0f)
    angle = -angle;

  return angle;
}

/** @brief Azimuth in half-turns.
 * @param p Point on the sphere.
 * @return Signed azimuth divided by pi. */
HS_HOT_INLINE inline float half_turns(const Vector &p) {
  return fast_atan2(p.z, p.x) / PI_F;
}

/**
 * @brief Arctangent of a ratio in [0, 1], accurate to about 1e-5 rad.
 * @param r Ratio in [0, 1].
 * @return atan(r) in [0, pi/4].
 * @details Odd degree-11 minimax polynomial; precise_atan2 folds the other
 * octants onto it.
 */
__attribute__((always_inline)) inline float atan_unit(float r) {
  const float r2 = r * r;
  return r * (0.99997726f +
              r2 * (-0.33262347f +
                    r2 * (0.19354346f +
                          r2 * (-0.11643287f +
                                r2 * (0.05265332f + r2 * -0.01172120f)))));
}

/**
 * @brief atan2 accurate to about 1e-5 rad.
 * @param y Y (numerator) coordinate.
 * @param x X (denominator) coordinate.
 * @return The angle of (x, y) in [-pi, pi]; 0 at the origin.
 * @details One divide and an odd degree-11 minimax arctangent on [0, 1].
 */
__attribute__((always_inline)) inline float precise_atan2(float y, float x) {
  const float abs_y = std::abs(y);
  const float abs_x = std::abs(x);
  const float most = fmaxf(abs_x, abs_y);
  if (!(most > 0.0f))
    return 0.0f;
  float angle = atan_unit(fminf(abs_x, abs_y) / most);
  if (abs_y > abs_x)
    angle = 1.57079633f - angle;
  if (x < 0.0f)
    angle = 3.14159265f - angle;
  return y < 0.0f ? -angle : angle;
}

/**
 * @brief Diamond pseudo-angle of (x, y), monotonic with atan2.
 * @tparam FoldSeam Fold a rounded 4.0 endpoint onto zero when true.
 * @param y Y (numerator) coordinate.
 * @param x X (denominator) coordinate.
 * @return The diamond angle in [0, 4), or [0, 4] when FoldSeam is false;
 *         0 when |x| + |y| < 1e-20.
 * @details Arc position along the diamond |x| + |y| = 1, walked
 * counter-clockwise from +x. Strictly monotonic with atan2, so it bins a
 * direction without a trig call. The near-origin fallback is not scale invariant.
 */
template <bool FoldSeam = true>
HS_HOT_INLINE constexpr float diamond_angle(float y, float x) {
  float d = __builtin_fabsf(x) + __builtin_fabsf(y);
  if (d < 1e-20f)
    return 0.0f;
  float r = y / d;
  if (y >= 0.0f)
    return (x >= 0.0f) ? r : (2.0f - r);
  if (x < 0.0f)
    return 2.0f - r;
  // A tiny negative r can round 4 + r to exactly 4.
  const float a = 4.0f + r;
  if constexpr (FoldSeam)
    return a >= 4.0f ? 0.0f : a;
  return a;
}

/**
 * @brief Fast reciprocal for positive normal inputs up to 2^125.
 * @param x Positive normal float no greater than 2^125 (about 4.25e37).
 * @return An approximation of 1 / x.
 * @details Float-bit seed refined by two Newton steps; peak relative error is
 * below 7e-6 over the stated domain, where the seed estimate remains normal.
 */
HS_O3_FN __attribute__((always_inline)) inline float fast_reciprocal(float x) {
  uint32_t bits;
  std::memcpy(&bits, &x, sizeof(bits));
  bits = 0x7ef311c3u - bits;
  float estimate;
  std::memcpy(&estimate, &bits, sizeof(estimate));
  estimate *= 2.0f - x * estimate;
  estimate *= 2.0f - x * estimate;
  return estimate;
}

/**
 * @brief Fast reciprocal square root for positive normal floats.
 * @tparam NEWTON_STEPS Newton refinements, one or two.
 * @param x Positive normal float; subnormal inputs lose accuracy.
 * @return An approximation of 1 / sqrt(x).
 * @details Bit-hack initial guess refined by the selected Newton steps;
 * the default two-step result has peak relative error ~5e-6 and is one-sided
 * low up to the rounding of the final multiply.
 */
template <int NEWTON_STEPS = 2> HS_O3_FN inline float fast_rsqrt(float x) {
  static_assert(NEWTON_STEPS == 1 || NEWTON_STEPS == 2);
  uint32_t i;
  std::memcpy(&i, &x, sizeof(i));
  i = 0x5f3759dfu - (i >> 1);
  float y;
  std::memcpy(&y, &i, sizeof(y));
  const float half = 0.5f * x;
  y = y * (1.5f - half * y * y);
  if constexpr (NEWTON_STEPS == 2)
    y = y * (1.5f - half * y * y);
  return y;
}

/**
 * @brief One Halley cube-root step split into numerator and denominator.
 * @param x Input value; x <= 0 yields num = 0, den = 1, leaving a shared
 * product unchanged.
 * @param num Receives the Halley numerator; cbrt(x) ~= num / den.
 * @param den Receives the Halley denominator.
 */
HS_O3_FN inline void cbrt_halley_terms(float x, float &num, float &den) {
  if (x <= 0.0f) {
    num = 0.0f;
    den = 1.0f;
    return;
  }
  uint32_t i;
  std::memcpy(&i, &x, sizeof(i));
  i = i / 3u + 0x2a514067u;
  float y;
  std::memcpy(&y, &i, sizeof(y));
  float c = y * y * y;
  num = y * (c + 2.0f * x);
  den = 2.0f * c + x;
}

/**
 * @brief Fast cube root for x in [~1e-29, ~3e28].
 * @param x Input value; x <= 0 returns 0.
 * @return An approximation of the cube root of `x`.
 * @details Bit-hack initial guess refined by one Halley step. Relative error
 * is about 2.3e-5 over that range; results underflow to 0 below ~1e-34.
 */
HS_O3_FN inline float fast_cbrt(float x) {
  float numerator, denominator;
  cbrt_halley_terms(x, numerator, denominator);
  return numerator / denominator;
}

/**
 * @brief Fast cube roots of three values sharing a single division.
 * @param x1 First input; same domain as fast_cbrt (x <= 0 yields 0).
 * @param x2 Second input.
 * @param x3 Third input.
 * @param o1 Cube root of `x1`.
 * @param o2 Cube root of `x2`.
 * @param o3 Cube root of `x3`.
 * @details Shared products can overflow or underflow even for unequal inputs.
 * Each numerator is approximately cbrt(x_i) times the product of 3*x_j over
 * all inputs, so it can overflow before the denominator when x_i > 1.
 * For equal inputs, overflow begins near 1.3e11 and accuracy degrades below
 * about 3e-13.
 */
HS_O3_FN inline void fast_cbrt3(float x1, float x2, float x3, float &o1,
                                float &o2, float &o3) {
  float n1, d1, n2, d2, n3, d3;
  cbrt_halley_terms(x1, n1, d1);
  cbrt_halley_terms(x2, n2, d2);
  cbrt_halley_terms(x3, n3, d3);
  const float inv = 1.0f / (d1 * d2 * d3);
  o1 = n1 * (d2 * d3) * inv;
  o2 = n2 * (d1 * d3) * inv;
  o3 = n3 * (d1 * d2) * inv;
}

/**
 * @brief Fast cube roots of six values sharing a single division.
 * @param x Six inputs; same domain as fast_cbrt (x <= 0 yields 0).
 * @param o Six outputs, the cube roots of the corresponding inputs.
 * @details Shared products can overflow or underflow even for unequal inputs.
 * Each numerator is approximately cbrt(x_i) times the product of 3*x_j over
 * all inputs, so it can overflow before the denominator when x_i > 1.
 * For equal inputs, overflow begins near 4.2e5 and accuracy degrades below
 * about 2e-7.
 */
HS_O3_FN inline void fast_cbrt6(const float x[6], float o[6]) {
  float n[6], d[6];
  for (int i = 0; i < 6; ++i)
    cbrt_halley_terms(x[i], n[i], d[i]);
  // pre[i] * suf[i] is the product of every denominator but d[i].
  float pre[6], suf[6];
  pre[0] = 1.0f;
  for (int i = 1; i < 6; ++i)
    pre[i] = pre[i - 1] * d[i - 1];
  suf[5] = 1.0f;
  for (int i = 4; i >= 0; --i)
    suf[i] = suf[i + 1] * d[i + 1];
  const float inv = 1.0f / (pre[5] * d[5]);
  for (int i = 0; i < 6; ++i)
    o[i] = n[i] * (pre[i] * suf[i]) * inv;
}

/** @brief Absolute angular error bound in radians on [-1, 1]. */
inline constexpr double FAST_ACOS_MAX_ERROR = 1e-4;
/// Measured peak error of `fast_acos` on [-1, 1], radians.
inline constexpr float FAST_ACOS_PEAK_ERROR = 5.1e-5f;

/**
 * @brief Fast acos from a cubic in |x| scaled by sqrt(1 - |x|).
 * @param x Input value, expected in [-1, 1] (clamped internally).
 * @return The arc cosine in radians; zero for NaN.
 * @details Measured peak error in radians is `FAST_ACOS_PEAK_ERROR`.
 */
__attribute__((always_inline)) inline float fast_acos(float x) {
  const float ax = fminf(std::abs(x), 1.0f);
  float result =
      sqrtf(1.0f - ax) *
      (1.5707963f + ax * (-0.2132209f + ax * (0.0777570f + ax * -0.0215124f)));
  return x < 0.0f ? PI_F - result : result;
}

/**
 * @brief Fast exp for non-positive arguments.
 * @tparam CheckExponent Saturate out-of-range exponents if true. Otherwise
 *         x must be finite and in [-87, 0].
 * @param x Argument; the domain is x <= 0.
 * @return An approximation of e^x.
 * @details exp(x) = 2^(x*log2e): an integer power from the exponent bits times
 * a quartic for the fraction, continuous across exponent boundaries. Peak
 * relative error ~5.1e-6 over [-30, 0].
 */
template <bool CheckExponent>
HS_HOT_INLINE inline float fast_expf_impl(float x) {
  HS_AUDIT_CHECK(x <= 0.0f);
  float y = x * 1.442695041f; // log2(e)
  float fi = floorf(y);
  float f = y - fi; // [0, 1)
  float p =
      1.0f + f * (0.69303227f +
                  f * (0.24137937f + f * (0.05203249f + f * 0.01355588f)));
  // Bounds the packed exponent on both sides so (int)fi cannot overflow; the
  // negated compare also takes the NaN branch.
  if constexpr (CheckExponent)
    if (!(std::fabs(fi) <= 126.0f))
      return fi > 0.0f ? std::numeric_limits<float>::infinity() : 0.0f;
  int i = (int)fi;
  uint32_t bits = (uint32_t)(i + 127) << 23;
  float scale;
  std::memcpy(&scale, &bits, sizeof(scale));
  return p * scale;
}

/** @brief Approximates exp for non-positive arguments.
 * @param x Non-positive exponential argument.
 * @return Approximation of exp(x), or zero on exponent underflow.
 * @warning With audit checks off, NaN returns zero and positive arguments
 *          above the supported exponent range return +Inf. */
inline float fast_expf(float x) { return fast_expf_impl<true>(x); }

/** @brief Evaluates the same polynomial for finite inputs in [-87, 0].
 * @param x Finite argument in [-87, 0].
 * @return Approximation of exp(x). */
HS_HOT_INLINE inline float fast_expf_normal_range(float x) {
  HS_AUDIT_CHECK(x >= -87.0f && x <= 0.0f);
  return fast_expf_impl<false>(x);
}

/**
 * @brief Bhaskara I sine approximation for an angle in [0, π].
 * @param x Angle in radians, in [0, π].
 * @param sign Sign of the half-period `x` was folded out of, +1 or -1.
 * @return The approximate sine, `sign * sin(x)`.
 * @details Shared by the fast sine and cosine paths.
 */
__attribute__((always_inline)) inline float bhaskara_sinf(float x, float sign) {
  float xpi = x * (PI_F - x);
  return sign * (16.0f * xpi) / (5.0f * PI_F * PI_F - 4.0f * xpi);
}

/**
 * @brief Fast sine for an angle already reduced into [0, 2π).
 * @param x Angle in radians, in [0, 2π).
 * @return The approximate sine of `x`.
 */
__attribute__((always_inline)) inline float sinf_0_2pi(float x) {
  float sign = 1.0f;
  if (x > PI_F) {
    x -= PI_F;
    sign = -1.0f;
  }
  return bhaskara_sinf(x, sign);
}

/**
 * @brief Fast sine using the Bhaskara I approximation.
 * @param x Angle in radians (range-reduced internally).
 * @return The approximate sine of `x`.
 * @details Absolute error <= 1.7e-3 (~0.1 degrees); relative error is large
 * near the zeros.
 * @warning Accuracy degrades for large |x|: the `x - floor(x/2π)·2π` range
 * reduction loses precision as a float's ULP grows past the period.
 */
__attribute__((always_inline)) inline float fast_sinf(float x) {
  constexpr float INV_2_PI = 1.0f / (2.0f * PI_F);
  return sinf_0_2pi(x - floorf(x * INV_2_PI) * (2.0f * PI_F));
}

/**
 * @brief Fast cosine, equal to fast_sinf(x + π/2).
 * @param x Angle in radians.
 * @return The approximate cosine of `x`.
 * @details Reduces x into [-π/2, 3π/2) and applies the quarter-turn shift
 * last. On [0, π] it matches fast_sincosf_0_pi bit for bit when
 * floating-point reassociation is disabled.
 * @warning Accuracy degrades for large |x|: the `x - floor(x/2π)·2π` range
 * reduction loses precision as a float's ULP grows past the period.
 */
__attribute__((always_inline)) inline float fast_cosf(float x) {
  constexpr float INV_2_PI = 1.0f / (2.0f * PI_F);
  float r = x - floorf(x * INV_2_PI + 0.25f) * (2.0f * PI_F);
  return sinf_0_2pi(r + PI_F * 0.5f);
}

/**
 * @brief Fast sine and cosine for an angle in [0, π].
 * @param x Angle in radians.
 * @param s Approximate sine of x.
 * @param c Approximate cosine of x.
 * @details For positive x or +0.0, outputs match fast_sinf(x) and
 * fast_cosf(x) bit for bit when floating-point reassociation is disabled.
 * @warning The sine branch has no range reduction and no sign tracking; for
 * x outside [0, π] it returns the wrong value, so callers must bound x.
 */
__attribute__((always_inline)) inline void fast_sincosf_0_pi(float x, float &s,
                                                             float &c) {
  HS_AUDIT_CHECK(x >= 0.0f && x <= PI_F);
  s = bhaskara_sinf(x, 1.0f);
  c = sinf_0_2pi(x + PI_F * 0.5f);
}

/**
 * @brief Divide-free sine and cosine for an angle in [0, π].
 * @param x Angle in radians.
 * @param s Output sine.
 * @param c Output cosine.
 * @details Evaluates minimax polynomials of r = x - π/2: degree 8 in r for
 * the sine and degree 9 for the cosine. Absolute error is below 3e-7 across
 * the domain.
 * @warning For x outside [0, π] the error grows with the polynomial tail;
 * callers must bound x.
 */
__attribute__((always_inline)) inline void poly_sincosf_0_pi(float x, float &s,
                                                             float &c) {
  HS_AUDIT_CHECK(x >= 0.0f && x <= PI_F);
  const float r = x - PI_F * 0.5f;
  const float r2 = r * r;
  s = 0.99999995329f +
      r2 * (-0.49999905115f +
            r2 * (0.041663579924f +
                  r2 * (-0.0013853672957f + r2 * 2.3153287771e-05f)));
  c = -r * (0.99999997653f +
            r2 * (-0.16666647600f +
                  r2 * (0.0083328993172f +
                        r2 * (-0.00019800870025f + r2 * 2.5904378421e-06f))));
}

/**
 * @brief cos(s) and sin(s)/s of a short arc s, from its square.
 * @param arc_sq Squared arc, radians squared.
 * @param cosine Output cos(s).
 * @param sinc Output sin(s)/s.
 * @details Both carried to their degree-6 Taylor terms: truncation error is
 * under ~1e-7 within half a radian and grows as the eighth power of the arc
 * beyond it. Nothing here clamps the arc; callers must bound it.
 */
__attribute__((always_inline)) inline void
small_arc_cos_sinc(float arc_sq, float &cosine, float &sinc) {
  cosine =
      1.0f +
      arc_sq * (-0.5f + arc_sq * (1.0f / 24.0f + arc_sq * (-1.0f / 720.0f)));
  sinc = 1.0f + arc_sq * (-1.0f / 6.0f + arc_sq * (1.0f / 120.0f +
                                                   arc_sq * (-1.0f / 5040.0f)));
}

/**
 * @brief Sine of a double, by its Taylor series for a small argument.
 * @param x Angle, radians.
 * @return `sin(x)`, well within float rounding.
 */
HS_HOT_INLINE inline double series_sin(double x) {
  if (!(fabs(x) < 0.5))
    return sin(x);
  const double x2 = x * x;
  return x *
         (1.0 +
          x2 * (-1.0 / 6.0 +
                x2 * (1.0 / 120.0 +
                      x2 * (-1.0 / 5040.0 + x2 * (1.0 / 362880.0 +
                                                  x2 * (-1.0 / 39916800.0))))));
}

/**
 * @brief Cosine of a double, by its Taylor series for a small argument.
 * @param x Angle, radians.
 * @return `cos(x)`, well within float rounding.
 */
HS_HOT_INLINE inline double series_cos(double x) {
  if (!(fabs(x) < 0.5))
    return cos(x);
  const double x2 = x * x;
  return 1.0 + x2 * (-1.0 / 2.0 +
                     x2 * (1.0 / 24.0 +
                           x2 * (-1.0 / 720.0 +
                                 x2 * (1.0 / 40320.0 +
                                       x2 * (-1.0 / 3628800.0 +
                                             x2 * (1.0 / 479001600.0))))));
}

inline Spherical::Spherical(const Vector &v) {
  Vector n(v);
  n.normalize();
  // theta is in [-π, π], not [0, 2π), and arbitrary at the poles.
  theta = fast_atan2(n.z, n.x);
  phi = fast_acos(n.y);
}

} // namespace math
