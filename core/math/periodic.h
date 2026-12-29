/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file periodic.h
 * @brief Scalar periodic wrapping and circular distances.
 */

#include <algorithm>
#include <cmath>
#include <limits>
#include <type_traits>
#include "core/platform/platform.h"

namespace math {

/** @brief Reduces a bounded displacement with nearest-even period ties.
 * @param value Displacement whose quotient fits in an int and whose period
 *              multiple retains sub-period precision in a float.
 * @param period Positive period.
 * @return Remainder in [-period/2, period/2]. Use std::remainder for unbounded quotients. */
HS_HOT_INLINE inline float centered_remainder(float value, float period) {
  const int quotient = static_cast<int>(value / period);
  float result = value - static_cast<float>(quotient) * period;
  const float half = period * 0.5f;
  if (result > half || (result == half && (quotient & 1)))
    result -= period;
  else if (result < -half || (result == -half && (quotient & 1)))
    result += period;
  return result;
}

/** @brief Lifts a coordinate to its periodic copy nearest a reference.
 * @param value Coordinate; `value - reference` meets the bounds of
 *              `centered_remainder`.
 * @param reference Unwrapped reference coordinate.
 * @param period Positive period.
 * @return Nearest copy, with ties resolved to even period multiples. */
HS_HOT_INLINE inline float nearest_copy(float value, float reference,
                                        float period) {
  return reference + centered_remainder(value - reference, period);
}

/**
 * @brief Wraps into [0, period]; requires a positive period.
 * @details Returns `period` only when adding a negative remainder no larger
 *   in magnitude than half an ulp of `period` rounds back to `period`.
 * @tparam T Floating-point type.
 * @param value Value to wrap.
 * @param period Positive period.
 * @return `value` modulo `period`, in [0, period].
 */
template <typename T>
__attribute__((always_inline)) inline T wrap_positive_closed(T value,
                                                             T period) {
  static_assert(std::is_floating_point_v<T>);
  // Strict bounds retain fmod's signed zero at exact multiples.
  T result = std::isfinite(period) && std::fabs(value) < period
                 ? value
                 : std::fmod(value, period);
  if (result < 0)
    result += period;
  return result;
}

/**
 * @brief Wraps into [0, period); requires a positive period.
 * @tparam T Arithmetic type.
 * @param value Value to wrap.
 * @param period Positive period.
 * @return `value` modulo `period`, in [0, period).
 */
template <typename T> constexpr T wrap_positive(T value, T period) {
  if constexpr (std::is_floating_point_v<T>) {
    const T result = wrap_positive_closed(value, period);
    return result >= period ? T{0} : result;
  } else {
    const T result = static_cast<T>(value % period);
    return result < 0 ? static_cast<T>(result + period) : result;
  }
}

/**
 * @brief Wraps a floating-point value around a modulo base (m).
 * @details Requires m > 0 (audit check); without audits a non-positive or NaN
 *   base takes the same floor. An all-integral call is rejected; use the exact
 *   `wrap(int, int)` overload.
 * @tparam T The type of the value being wrapped (e.g., float).
 * @tparam U The type of the modulo base.
 * @param x Finite value to wrap.
 * @param m Positive modulo base, floored to the result type's minimum normal.
 * @return The wrapped value in [0, effective base), as `std::common_type_t<T, U>`
 *   (preserves the float math, so `wrap(3, 2.5f)` yields 0.5f).
 */
template <typename T, typename U>
inline std::common_type_t<T, U> wrap(T x, U m) {
  static_assert(
      !(std::is_integral_v<T> && std::is_integral_v<U>),
      "wrap(integral, integral) has no floating-point base floor; use "
      "the exact wrap(int, int) overload");
  using R = std::common_type_t<T, U>;
  HS_AUDIT_CHECK(m > 0);
  // fmax(NaN, y) == y also floors a NaN base.
  const R mm = std::fmax(static_cast<R>(m), std::numeric_limits<R>::min());
  return wrap_positive(static_cast<R>(x), mm);
}

/**
 * @brief Wraps a phase into [0, 1], including a rounded upper endpoint.
 * @param t Finite value to wrap.
 * @return Fractional turn, strictly below one for nonnegative input.
 */
__attribute__((always_inline)) inline float wrap_t_closed(float t) {
  return t - floorf(t);
}

/**
 * @brief Fast floating point modulo for 1.0.
 * @param t Finite value to wrap.
 * @return The wrapped value in the range [0.0, 1.0).
 * @details For tiny negative t, `t - floorf(t)` rounds up to exactly 1.0f;
 *   the guard folds that boundary back to 0.
 */
__attribute__((always_inline)) inline float wrap_t(float t) {
  float r = wrap_t_closed(t);
  return r >= 1.0f ? 0.0f : r;
}

/**
 * @brief Wraps an integer value around a modulo base (m).
 * @param x The value to wrap.
 * @param m The modulo base.
 * @return The wrapped value in the range [0, m), or x when m <= 0.
 */
inline int wrap(int x, int m) {
  if (m <= 0)
    return x;
  return wrap_positive(x, m);
}

/**
 * @brief Single-step integer wrap into [0, W), assuming x is at most one period
 * out of range (i.e. x is in [-W, 2*W)).
 * @param x The value to wrap; must lie in [-W, 2*W).
 * @param W The modulo base (period length).
 * @return The wrapped value in the range [0, W).
 */
inline int fast_wrap(int x, int W) {
  HS_AUDIT_CHECK(x >= -W && x < 2LL * W);
  if (x >= W)
    return x - W;
  if (x < 0)
    return x + W;
  return x;
}

/**
 * @brief Single-step wrap of a sub-pixel column into [0, W), assuming x is at
 * most one period out of range (i.e. x is in [-W, 2*W)).
 * @param x The value to wrap; must lie in [-W, 2*W).
 * @param W The modulo base (period length).
 * @return The wrapped value in the range [0, W).
 * @details For tiny negative x, `x + period` rounds up to exactly `period`,
 *   violating the half-open contract; the guard folds that boundary back to 0.
 */
HS_HOT_INLINE inline float fast_wrap(float x, int W) {
  const float period = static_cast<float>(W);
  HS_AUDIT_CHECK(x >= -period && x < 2.0f * period);
  if (x >= period)
    return x - period;
  if (x < 0.0f) {
    const float r = x + period;
    return r >= period ? 0.0f : r;
  }
  return x;
}

/**
 * @brief Calculates the shortest distance (either forwards or backwards)
 * between two points on a circular domain.
 * @param a The first position.
 * @param b The second position.
 * @param m Positive domain length, floored to the minimum normal float.
 * @return The shortest distance in [0, effective domain length / 2].
 */
inline float shortest_distance(float a, float b, float m) {
  HS_AUDIT_CHECK(m > 0.0f);
  m = std::fmax(m, std::numeric_limits<float>::min());
  if (a >= 0.0f && a < m && b >= 0.0f && b < m) {
    const float d = std::fabs(a - b);
    return std::min(d, (m - std::max(a, b)) + std::min(a, b));
  }
  const float ar = std::remainder(a, m);
  const float br = std::remainder(b, m);
  const float d = std::fabs(ar - br);
  const float seam =
      (m * 0.5f - std::max(ar, br)) + (m * 0.5f + std::min(ar, br));
  return std::min(d, seam);
}

} // namespace math
