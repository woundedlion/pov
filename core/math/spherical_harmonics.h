/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file spherical_harmonics.h
 * @brief Real spherical harmonics evaluated in Cartesian form on the unit
 *        sphere.
 */

#include <cmath>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <utility>

#include "core/math/3dmath.h"

namespace SHMath {
/** @brief Largest degree represented by the fixed polynomial table. */
inline constexpr int MAX_POLYNOMIAL_DEGREE = 8;

/** @brief Flat index in a triangular table of harmonic modes.
 * @param l Degree.
 * @param m Nonnegative order within the degree.
 * @return Index of mode (l, m). */
constexpr int mode_index(int l, int m) { return l * (l + 1) / 2 + m; }

/** @brief Offset of one parity-compressed Legendre polynomial.
 * @param l Degree.
 * @param m Nonnegative order.
 * @return First coefficient index. */
constexpr int polynomial_offset(int l, int m) {
  int offset = 0;
  for (int degree = 0; degree <= l; ++degree)
    for (int order = 0; order <= degree; ++order) {
      if (degree == l && order == m)
        return offset;
      offset += (degree - order) / 2 + 1;
    }
  return offset;
}

/** @brief Constant-time offsets indexed by l*(l+1)/2+m. */
inline constexpr auto LEGENDRE_OFFSETS HS_PROGMEM_UNIQUE(legendre_offsets) =
    [] {
      std::array<uint8_t,
                 mode_index(MAX_POLYNOMIAL_DEGREE, MAX_POLYNOMIAL_DEGREE) + 1>
          result{};
      for (int l = 0; l <= MAX_POLYNOMIAL_DEGREE; ++l)
        for (int m = 0; m <= l; ++m)
          result[mode_index(l, m)] =
              static_cast<uint8_t>(polynomial_offset(l, m));
      return result;
    }();

/** @brief Builds reduced Legendre coefficients by upward recurrence.
 * @return Parity-compressed coefficients in ascending powers. */
constexpr auto make_legendre_coefficients() {
  std::array<float,
             polynomial_offset(MAX_POLYNOMIAL_DEGREE, MAX_POLYNOMIAL_DEGREE) +
                 1>
      result{};
  for (int m = 0; m <= MAX_POLYNOMIAL_DEGREE; ++m) {
    std::array<double, MAX_POLYNOMIAL_DEGREE + 1> previous{}, current{};
    current[0] = 1.0;
    for (int l = m; l <= MAX_POLYNOMIAL_DEGREE; ++l) {
      const int parity = (l - m) % 2;
      const int offset = polynomial_offset(l, m);
      for (int i = parity; i <= l - m; i += 2)
        result[offset + i / 2] = static_cast<float>(current[i]);
      std::array<double, MAX_POLYNOMIAL_DEGREE + 1> next{};
      for (int i = 0; i <= MAX_POLYNOMIAL_DEGREE; ++i) {
        if (i > 0)
          next[i] = (2.0 * l + 1.0) * current[i - 1] / (l + 1 - m);
        next[i] -= (l + m) * previous[i] / (l + 1 - m);
      }
      previous = current;
      current = next;
    }
  }
  return result;
}

/** @brief Reduced Legendre polynomial coefficients. */
inline constexpr auto LEGENDRE_COEFFICIENTS
    HS_PROGMEM_UNIQUE(legendre_coefficients) = make_legendre_coefficients();
static_assert(polynomial_offset(MAX_POLYNOMIAL_DEGREE, MAX_POLYNOMIAL_DEGREE) <=
              UINT8_MAX);
/**
 * @brief Factorial of n as a float.
 * @param n Non-negative integer whose factorial is computed; kept small.
 * @return n! as a float.
 */
inline float factorial(int n) {
  if (n <= 1)
    return 1.0f;
  float result = 1.0f;
  for (int i = 2; i <= n; i++)
    result *= i;
  return result;
}

/**
 * @brief Seed P_m^m of the associated Legendre recurrence, with its
 *        sin(phi)^m factor divided out.
 * @param m Order (m >= 0).
 * @return (-1)^m (2m - 1)!!, independent of the polynomial argument.
 */
inline float legendre_seed(int m) {
  float pmm = 1.0f;
  float fact = 1.0f;
  for (int i = 1; i <= m; i++) {
    pmm *= -fact;
    fact += 2.0f;
  }
  return pmm;
}

/** @brief Evaluates a tabulated reduced Legendre polynomial and slope.
 * @param l Degree in [0, MAX_POLYNOMIAL_DEGREE].
 * @param m Order in [0, l].
 * @param x Polynomial argument.
 * @return Polynomial value and slope with respect to x. */
HS_HOT_INLINE inline std::pair<float, float>
reduced_legendre_and_slope(int l, int m, float x) {
  const int degree = l - m;
  const int offset = LEGENDRE_OFFSETS[mode_index(l, m)];
  const float square = x * x;
  float series = LEGENDRE_COEFFICIENTS[offset + degree / 2];
  float series_slope = 0.0f;
  for (int i = degree / 2 - 1; i >= 0; --i) {
    series_slope = series_slope * square + series;
    series = series * square + LEGENDRE_COEFFICIENTS[offset + i];
  }
  const bool odd = degree % 2;
  const float q = odd ? x * series : series;
  const float dq =
      odd ? series + 2.0f * square * series_slope : 2.0f * x * series_slope;
  return {q, dq};
}

/**
 * @brief Associated Legendre polynomial with its sin(phi)^m factor and its
 *        P_m^m seed divided out.
 * @param l Degree (l >= 0).
 * @param m Order (0 <= m <= l).
 * @param x Argument, equal to cos(phi) with |x| <= 1.
 * @return P_l^m(x) / ((1 - x²)^(m/2) * P_m^m), a polynomial in x.
 * @details Degrees above MAX_POLYNOMIAL_DEGREE use recurrence.
 */
inline float reduced_legendre(int l, int m, float x) {
  if (l >= 0 && l <= MAX_POLYNOMIAL_DEGREE && m >= 0 && m <= l)
    return reduced_legendre_and_slope(l, m, x).first;
  float pmm = 1.0f;
  if (l == m)
    return pmm;

  float pmmp1 = x * (2.0f * m + 1.0f);
  if (l == m + 1)
    return pmmp1;

  float pll = 0;
  for (int ll = m + 2; ll <= l; ll++) {
    pll = ((2.0f * ll - 1.0f) * x * pmmp1 - (ll + m - 1.0f) * pmm) / (ll - m);
    pmm = pmmp1;
    pmmp1 = pll;
  }
  return pll;
}

/** @brief Derivative of a reduced Legendre polynomial.
 * @param l Degree in [0, MAX_POLYNOMIAL_DEGREE].
 * @param m Order in [0, l].
 * @param x Polynomial argument.
 * @return Derivative with respect to x. */
HS_FLASH_INLINE inline float reduced_legendre_derivative(int l, int m,
                                                         float x) {
  HS_CHECK(l >= 0 && l <= MAX_POLYNOMIAL_DEGREE && m >= 0 && m <= l,
           "Legendre derivative: unsupported mode");
  return reduced_legendre_and_slope(l, m, x).second;
}

/**
 * @brief Precompute the spherical-harmonic normalization factor for (l, m).
 * @param l Degree (l >= 0).
 * @param m Order in [-l, l].
 * @return Normalization factor N, constant per shape.
 * @details Traps on |m| > l. Ratios smaller than the float range may
 * underflow to zero.
 */
inline float normalization(int l, int m) {
  HS_CHECK(l >= 0 && m >= -l && m <= l,
           "spherical harmonic normalization: order %d is outside [-%d, %d]", m,
           l, l);
  const int abs_m = std::abs(m);
  float ratio = 1.0f;
  for (int64_t i = static_cast<int64_t>(l) + abs_m; i > l - abs_m; --i)
    ratio /= static_cast<float>(i);
  float n = sqrtf(((2.0f * l + 1.0f) / (4.0f * math::PI_F)) * ratio);
  return (m != 0) ? math::SQRT_2 * n : n;
}

/**
 * @brief Per-mode constant factor spherical_harmonic() expects as its scale.
 * @param l Degree (l >= 0).
 * @param m Order in [-l, l].
 * @return normalization(l, m) times the Legendre seed P_|m|^|m|.
 */
inline float harmonic_scale(int l, int m) {
  if (l <= MAX_POLYNOMIAL_DEGREE || m < -l || m > l) {
    const float norm = normalization(l, m);
    return norm * legendre_seed(std::abs(m));
  }
  const int order = std::abs(m);
  double scale = sqrt((2.0 * l + 1.0) / ((order ? 2.0 : 4.0) * math::PI_F));
  for (int64_t i = 1; i <= order; ++i) {
    const double numerator = 2.0 * i - 1.0;
    const double lower = l - order + numerator;
    scale *= -numerator / sqrt(lower * (lower + 1.0));
  }
  return static_cast<float>(scale);
}

/**
 * @brief Evaluate a real spherical harmonic with a precomputed scale.
 * @param l Degree (l >= 0).
 * @param m Order in [-l, l]; sign selects cos/sin azimuthal factor.
 * @param p Unit direction in the shape's local frame; y is cos(phi).
 * @param scale Precomputed per-mode factor from harmonic_scale(l, m).
 * @return The harmonic value.
 * @details sin(phi)^|m| * cos(|m| theta) is Re((x + iz)^|m|), and the sine
 * counterpart is Im, so the (1 - y²)^(|m|/2) factor of P_l^m is exactly what
 * the Cartesian power supplies.
 */
inline float spherical_harmonic(int l, int m, const math::Vector &p,
                                float scale) {
  int abs_m = std::abs(m);
  float re = 1.0f, im = 0.0f;
  for (int i = 0; i < abs_m; i++) {
    float next_re = re * p.x - im * p.z;
    im = re * p.z + im * p.x;
    re = next_re;
  }
  float q = reduced_legendre(l, abs_m, hs::clamp(p.y, -1.0f, 1.0f));
  return scale * q * ((m < 0) ? im : re);
}

/** @brief Evaluates an admitted harmonic mode with optional scalar output.
 * @param l Degree in [0, MAX_POLYNOMIAL_DEGREE].
 * @param m Nonnegative order in [0, l].
 * @param p Cartesian point.
 * @param scale Prepared harmonic scale.
 * @param phase Complex phase multiplying the azimuthal power.
 * @param value Receives the scalar value when non-null.
 * @return Ambient gradient of the polynomial extension. */
HS_HOT_INLINE inline math::Vector
evaluate_harmonic_unchecked(int l, int m, const math::Vector &p, float scale,
                            math::Complex phase, float *value) {
  HS_AUDIT_CHECK(l >= 0 && l <= MAX_POLYNOMIAL_DEGREE && m >= 0 && m <= l);
  math::Complex power(1.0f, 0.0f), previous;
  const math::Complex w(p.x, p.z);
  for (int i = 0; i < m; ++i) {
    previous = power;
    power = power * w;
  }
  const math::Complex derivative = phase * previous * static_cast<float>(m);
  const auto [q, dq] = reduced_legendre_and_slope(l, m, p.y);
  const float azimuth = (phase * power).re;
  if (value)
    *value = scale * q * azimuth;
  return {scale * q * derivative.re, scale * dq * azimuth,
          -scale * q * derivative.im};
}

/** @brief Evaluates the gradient for an admitted harmonic mode.
 * @param l Degree in [0, MAX_POLYNOMIAL_DEGREE].
 * @param m Nonnegative order in [0, l].
 * @param p Cartesian point.
 * @param scale Prepared harmonic scale.
 * @param phase Complex phase multiplying the azimuthal power.
 * @return Ambient gradient of the polynomial extension. */
HS_HOT_FLASH_MEMBER inline math::Vector
spherical_harmonic_gradient_unchecked(int l, int m, const math::Vector &p,
                                      float scale, math::Complex phase) {
  return evaluate_harmonic_unchecked(l, m, p, scale, phase, nullptr);
}

/** @brief Cartesian gradient of a phased real harmonic.
 * @param l Degree in [0, MAX_POLYNOMIAL_DEGREE].
 * @param m Nonnegative order in [0, l].
 * @param p Cartesian point.
 * @param scale Prepared harmonic scale.
 * @param phase Complex phase multiplying the azimuthal power.
 * @return Ambient gradient of the polynomial extension. */
inline math::Vector
spherical_harmonic_gradient(int l, int m, const math::Vector &p, float scale,
                            math::Complex phase = {1.0f, 0.0f}) {
  HS_CHECK(l >= 0 && l <= MAX_POLYNOMIAL_DEGREE && m >= 0 && m <= l,
           "harmonic gradient: unsupported mode");
  return spherical_harmonic_gradient_unchecked(l, m, p, scale, phase);
}

/**
 * @brief Decode a flat harmonic index into its (l, m) pair.
 * @param idx Flat index where idx = l*l + l + m; must be non-negative.
 * @return Pair {l, m} with l = floor(sqrt(idx)) and m in [-l, l].
 * @details Corrects the rounded float-square-root seed to the exact integer
 * floor (l*l <= idx < (l+1)*(l+1)), keeping the returned order in [-l, l].
 */
inline std::pair<int, int> decode_lm(int idx) {
  HS_CHECK(idx >= 0, "decode_lm: flat index %d is negative", idx);
  int l = static_cast<int>(sqrtf(static_cast<float>(idx)));
  while (static_cast<int64_t>(l + 1) * (l + 1) <= idx)
    ++l;
  while (l > 0 && static_cast<int64_t>(l) * l > idx)
    --l;
  return {l, idx - l * l - l};
}
} // namespace SHMath
