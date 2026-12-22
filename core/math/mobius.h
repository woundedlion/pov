/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file mobius.h
 * @brief Fractional-linear complex transforms and their sphere mappings.
 */

#include <cmath>
#include "core/math/spherical.h"
#include "core/math/stereographic.h"

namespace math {

/**
 * @brief Threshold on squared |p| and on s for the projective-infinity
 * representative, and on |n|^2 + |m|^2 for rescaling the mapped pair.
 */
inline constexpr float MOBIUS_POLE_EPS = 1e-12f;

namespace mobius_detail {
/**
 * @brief project_div's saturated result.
 * @param num Numerator.
 * @param den Divisor.
 * @return The infinity sentinel along num * conj(den), along num when den is
 * zero, or (0,0) when num is zero.
 */
HS_FLASH_MEMBER inline math::Complex
saturated_quotient(const math::Complex &num, const math::Complex &den) {
  // Normalize each operand by its larger component first: a value squared far
  // above the sentinel overflows to infinity and one far below it underflows to
  // zero, and either collapses the direction onto the origin.
  const float peak = fmaxf(std::abs(num.re), std::abs(num.im));
  if (peak == 0.0f)
    return math::Complex(0, 0);
  float re = num.re / peak;
  float im = num.im / peak;
  const float den_peak = fmaxf(std::abs(den.re), std::abs(den.im));
  if (den_peak > 0.0f) {
    const float d_re = den.re / den_peak;
    const float d_im = den.im / den_peak;
    const float q_re = re * d_re + im * d_im;
    im = im * d_re - re * d_im;
    re = q_re;
  }
  return projections::stereographic_detail::radial_scale(
      math::Complex(re, im), sqrtf(re * re + im * im), projections::STEREO_INF);
}
} // namespace mobius_detail

/**
 * @brief Projection-domain complex division for the stereographic/Mobius maps.
 * @param num Numerator.
 * @param den Divisor.
 * @return num/den, except a quotient whose magnitude would reach STEREO_INF
 * clamps to the infinity sentinel along the quotient's direction (the
 * numerator's when the divisor is zero), and an exactly zero numerator returns
 * (0,0).
 */
inline math::Complex project_div(const math::Complex &num,
                                 const math::Complex &den) {
  float den_re = den.re;
  float den_im = den.im;
  float num_re = num.re;
  float num_im = num.im;
  float denom = den_re * den_re + den_im * den_im;
  if (denom < std::numeric_limits<float>::min() &&
      (den_re != 0.0f || den_im != 0.0f)) {
    den_re *= COMPLEX_UNDERFLOW_LIFT;
    den_im *= COMPLEX_UNDERFLOW_LIFT;
    num_re *= COMPLEX_UNDERFLOW_LIFT;
    num_im *= COMPLEX_UNDERFLOW_LIFT;
    denom = den_re * den_re + den_im * den_im;
  }
  float num_mag = num_re * num_re + num_im * num_im;
  if (!(num_mag <
        denom * (projections::STEREO_INF * projections::STEREO_INF)) ||
      !std::isfinite(denom)) [[unlikely]] {
    const double a = num.re, b = num.im, c = den.re, d = den.im;
    const double norm = c * c + d * d;
    constexpr double LIMIT = projections::STEREO_INF;
    if (!(a * a + b * b < norm * LIMIT * LIMIT))
      return mobius_detail::saturated_quotient(num, den);
    return {static_cast<float>((a * c + b * d) / norm),
            static_cast<float>((b * c - a * d) / norm)};
  }
  return math::Complex((num_re * den_re + num_im * den_im) / denom,
                       (num_im * den_re - num_re * den_im) / denom);
}

/** @brief Coefficients of a Mobius transform f(z) = (az + b) / (cz + d). */
struct MobiusParams {
  /// Coefficient a.
  math::Complex a;
  math::Complex b; /**< Coefficient b. */
  math::Complex c; /**< Coefficient c. */
  math::Complex d; /**< Coefficient d. */

  /**
   * @brief Default constructor producing the identity transform (a=d=1, b=c=0).
   */
  constexpr MobiusParams() : a(1, 0), b(0, 0), c(0, 0), d(1, 0) {}
  /**
   * @brief Constructs from four Complex coefficients.
   * @param coeff_a Coefficient a.
   * @param coeff_b Coefficient b.
   * @param coeff_c Coefficient c.
   * @param coeff_d Coefficient d.
   */
  constexpr MobiusParams(math::Complex coeff_a, math::Complex coeff_b,
                         math::Complex coeff_c, math::Complex coeff_d)
      : a(coeff_a), b(coeff_b), c(coeff_c), d(coeff_d) {}
  /**
   * @brief Constructs from eight floats (real/imaginary pairs per coefficient).
   * @param ar Real part of a.
   * @param ai Imaginary part of a.
   * @param br Real part of b.
   * @param bi Imaginary part of b.
   * @param cr Real part of c.
   * @param ci Imaginary part of c.
   * @param dr Real part of d.
   * @param di Imaginary part of d.
   */
  constexpr MobiusParams(float ar, float ai, float br, float bi, float cr,
                         float ci, float dr, float di)
      : a(ar, ai), b(br, bi), c(cr, ci), d(dr, di) {}
};

/**
 * @brief The cap a Mobius map sends a cap onto.
 * @param cap Cap whose cosine lies in (-1, 1).
 * @param inverse Nondegenerate coefficients of the map's inverse, in
 *        mobius_transform()'s stereographic chart.
 * @pre Fourth powers of nonzero coefficient components must stay in the
 *      normal float range.
 * @return The image cap.
 * @details In the chart z = (x + iz) / (1 - y), the cap is the region where
 * the Hermitian form [z 1]^H C [z 1] with C = [[y - k, x + iz], [x - iz,
 * -y - k]] is nonnegative. The image's form is N^H C N for the inverse's
 * matrix N, rescaled to a unit axis.
 */
HS_FLASH_MEMBER inline SphericalCap mobius_cap(const SphericalCap &cap,
                                               const MobiusParams &inverse) {
  const float top = cap.axis.y - cap.cosine;
  const float bottom = -cap.axis.y - cap.cosine;
  const Complex off(cap.axis.x, cap.axis.z);
  const Complex a_bar = inverse.a.conjugate();
  const Complex c_bar = inverse.c.conjugate();
  const float image_top = top * inverse.a.squared_magnitude() +
                          bottom * inverse.c.squared_magnitude() +
                          2.0f * (a_bar * off * inverse.c).re;
  const float image_bottom =
      top * inverse.b.squared_magnitude() +
      bottom * inverse.d.squared_magnitude() +
      2.0f * (inverse.b.conjugate() * off * inverse.d).re;
  const Complex image_off = a_bar * inverse.b * Complex(top, 0.0f) +
                            off * a_bar * inverse.d +
                            off.conjugate() * c_bar * inverse.b +
                            c_bar * inverse.d * Complex(bottom, 0.0f);
  const float half = 0.5f * (image_top - image_bottom);
  const float scale = 1.0f / sqrtf(image_off.squared_magnitude() + half * half);
  return {Vector(image_off.re * scale, half * scale, image_off.im * scale),
          -0.5f * (image_top + image_bottom) * scale};
}

/** @brief Projective inverse of a Mobius map.
 * @param params Nondegenerate transform coefficients.
 * @return Adjugate coefficients of the inverse map. */
HS_HOT_INLINE inline MobiusParams mobius_inverse(const MobiusParams &params) {
  const Complex NEGATIVE(-1.0f, 0.0f);
  return {params.d, params.b * NEGATIVE, params.c * NEGATIVE, params.a};
}

namespace mobius_detail {
/** @brief Homogeneous input and mapped complex coordinates. */
struct Homogeneous {
  float px;   ///< Real input numerator.
  float pz;   ///< Imaginary input numerator.
  float s;    ///< Input denominator.
  float n_re; ///< Real mapped numerator.
  float n_im; ///< Imaginary mapped numerator.
  float m_re; ///< Real mapped denominator.
  float m_im; ///< Imaginary mapped denominator.
};

/** @brief Maps a sphere point in homogeneous stereographic coordinates.
 * @param v Unit input vector.
 * @param params Transform coefficients.
 * @return Input representative and its mapped numerator and denominator. */
HS_HOT_INLINE inline Homogeneous homogeneous(const math::Vector &v,
                                             const MobiusParams &params) {
  float px = v.x, pz = v.z;
  float s = 1.0f - v.y;
  // The pole neighborhood uses the projective infinity representative (1 : 0).
  if (px * px + pz * pz < MOBIUS_POLE_EPS && s < MOBIUS_POLE_EPS) {
    px = 1.0f;
    pz = 0.0f;
    s = 0.0f;
  }
  return {px,
          pz,
          s,
          params.a.re * px - params.a.im * pz + params.b.re * s,
          params.a.re * pz + params.a.im * px + params.b.im * s,
          params.c.re * px - params.c.im * pz + params.d.re * s,
          params.c.re * pz + params.c.im * px + params.d.im * s};
}
} // namespace mobius_detail

/** @brief Traceless complex generator of a Mobius transform. */
struct MobiusGenerator {
  Complex alpha{}; ///< Diagonal entry.
  Complex beta{};  ///< Upper off-diagonal entry.
  Complex gamma{}; ///< Lower off-diagonal entry.
};

/** @brief Exponentiates a traceless complex generator.
 * @param generator Generator matrix.
 * @param t Signed flow duration.
 * @return Determinant-one transform, subject to float rounding. */
HS_FLASH_MEMBER inline MobiusParams mobius_exp(const MobiusGenerator &generator,
                                               float t = 1.0f) {
  const Complex t_value(t, 0.0f);
  const Complex square =
      (generator.alpha * generator.alpha + generator.beta * generator.gamma) *
      Complex(t * t, 0.0f);
  Complex cosine, factor;
  if (square.squared_magnitude() < 1e-8f) {
    const Complex fourth = square * square;
    cosine = Complex(1.0f, 0.0f) + square * Complex(0.5f, 0.0f) +
             fourth * Complex(1.0f / 24.0f, 0.0f);
    factor =
        t_value * (Complex(1.0f, 0.0f) + square * Complex(1.0f / 6.0f, 0.0f) +
                   fourth * Complex(1.0f / 120.0f, 0.0f));
  } else {
    const Complex delta = csqrt(square);
    const auto [hyperbolic_cosine, hyperbolic_sine] = ccosh_csinh(delta);
    cosine = hyperbolic_cosine;
    factor = t_value * (hyperbolic_sine / delta);
  }
  const Complex diagonal = factor * generator.alpha;
  return {cosine + diagonal, factor * generator.beta, factor * generator.gamma,
          cosine - diagonal};
}

/** @brief Principal projective logarithm of a nondegenerate Mobius matrix.
 * @param matrix Nondegenerate coefficient matrix.
 * @param root Square root of the determinant, with sign adjusted to the shorter arc.
 * @param delta Principal half-angle of the normalized map.
 * @return Traceless generator of the same projective map. */
HS_FLASH_MEMBER inline MobiusGenerator
mobius_log(const MobiusParams &matrix, Complex &root, Complex &delta) {
  Complex a = matrix.a / root, b = matrix.b / root;
  Complex c = matrix.c / root, d = matrix.d / root;
  Complex half_trace = (a + d) * Complex(0.5f, 0.0f);
  if (half_trace.re < 0.0f || (half_trace.re == 0.0f && half_trace.im < 0.0f)) {
    const Complex NEGATIVE(-1.0f, 0.0f);
    root = root * NEGATIVE;
    a = a * NEGATIVE;
    b = b * NEGATIVE;
    c = c * NEGATIVE;
    d = d * NEGATIVE;
    half_trace = half_trace * NEGATIVE;
  }
  delta = cacosh(half_trace);
  const Complex square = delta * delta;
  const Complex factor =
      square.squared_magnitude() < 1e-8f
          ? Complex(1.0f, 0.0f) - square * Complex(1.0f / 6.0f, 0.0f) +
                square * square * Complex(7.0f / 360.0f, 0.0f)
          : delta / csinh(delta);
  return {factor * ((a - d) * Complex(0.5f, 0.0f)), factor * b, factor * c};
}

/** @brief Principal projective logarithm of a nondegenerate Mobius matrix.
 * @param matrix Nondegenerate coefficient matrix.
 * @return Traceless generator of the same projective map. */
HS_FLASH_MEMBER inline MobiusGenerator mobius_log(const MobiusParams &matrix) {
  Complex root = csqrt(matrix.a * matrix.d - matrix.b * matrix.c);
  Complex delta;
  return mobius_log(matrix, root, delta);
}

/** @brief Composes two Mobius maps.
 * @param outer Map applied second.
 * @param inner Map applied first.
 * @return Coefficients of `outer(inner(z))`. */
inline MobiusParams mobius_compose(const MobiusParams &outer,
                                   const MobiusParams &inner) {
  return {outer.a * inner.a + outer.b * inner.c,
          outer.a * inner.b + outer.b * inner.d,
          outer.c * inner.a + outer.d * inner.c,
          outer.c * inner.b + outer.d * inner.d};
}

/** @brief Whether two coefficient sets are component-identical.
 * @param p First coefficients.
 * @param q Second coefficients.
 * @return True when every coefficient matches exactly. */
inline bool mobius_identical(const MobiusParams &p, const MobiusParams &q) {
  return p.a == q.a && p.b == q.b && p.c == q.c && p.d == q.d;
}

/** @brief Offset of a plane translation `z -> z + b` in any projective
 *         scale.
 * @param params Coefficients with c = 0 and a = d nonzero.
 * @return b / a. */
inline Complex mobius_translation(const MobiusParams &params) {
  HS_AUDIT_CHECK(params.c.re == 0.0f && params.c.im == 0.0f &&
                     params.a == params.d,
                 "mobius_translation: map must be a plane translation");
  return params.b / params.a;
}

/** @brief Geodesic between Mobius maps, `exp(t log(end start^-1)) start`.
 * @details The principal logarithm takes the shorter of the two elliptic
 * turns, as a slerp does. */
struct MobiusArc {
  MobiusParams from;      ///< Map at t = 0.
  MobiusGenerator step{}; ///< Generator of `end start^-1`.
  MobiusParams
      weighted_end; ///< Endpoint in the determinant scale of the start.
  Complex angle{};  ///< Half-angle for ill-conditioned endpoint blends.
  bool still;       ///< The endpoints are component-identical.

  /** @brief Holds one map over the whole interval.
   * @param map Nondegenerate map at every fraction. */
  explicit MobiusArc(const MobiusParams &map) : from(map), still(true) {}

  /** @brief Prepares the geodesic.
   * @param start Nondegenerate map at t = 0.
   * @param end Nondegenerate map at t = 1. */
  HS_FLASH_MEMBER MobiusArc(const MobiusParams &start, const MobiusParams &end)
      : from(start), still(mobius_identical(start, end)) {
    if (still)
      return;
    const MobiusParams relative = mobius_compose(end, mobius_inverse(start));
    const Complex ad = relative.a * relative.d;
    const Complex bc = relative.b * relative.c;
    const Complex det = ad - bc;
    if (det.squared_magnitude() >
        1e-8f * (ad.squared_magnitude() + bc.squared_magnitude())) {
      Complex root = csqrt(det);
      Complex delta;
      step = mobius_log(relative, root, delta);
      return;
    }
    // Cancellation in the relative determinant can mask a nonsingular map.
    const auto determinant = [](const MobiusParams &p) {
      const double ar = p.a.re, ai = p.a.im, br = p.b.re, bi = p.b.im;
      return Complex(static_cast<float>((ar * p.d.re - ai * p.d.im) -
                                        (br * p.c.re - bi * p.c.im)),
                     static_cast<float>((ar * p.d.im + ai * p.d.re) -
                                        (br * p.c.im + bi * p.c.re)));
    };
    const Complex start_det = determinant(start);
    Complex root = csqrt(start_det * determinant(end));
    step = mobius_log(relative, root, angle);
    const Complex weight = start_det / root;
    weighted_end = {end.a * weight, end.b * weight, end.c * weight,
                    end.d * weight};
  }

  /** @brief Evaluates the geodesic.
   * @param t Fraction in [0, 1].
   * @return The map at @p t, projectively equal to the end map at 1. */
  HS_HOT_FLASH_MEMBER MobiusParams sample(float t) const {
    if (still)
      return from;
    if (angle.squared_magnitude() > 1e-8f) {
      // Cayley-Hamilton form avoids cancellation in exp(step*t) times from.
      const Complex a = csinh(Complex(1.0f - t, 0) * angle);
      const Complex b = csinh(Complex(t, 0) * angle);
      return {a * from.a + b * weighted_end.a, a * from.b + b * weighted_end.b,
              a * from.c + b * weighted_end.c, a * from.d + b * weighted_end.d};
    }
    return mobius_compose(mobius_exp(step, t), from);
  }
};

/**
 * @brief Mobius Transformation: f(z) = (az + b) / (cz + d).
 * @param z The complex input point.
 * @param params The four transform coefficients.
 * @return The transformed complex point.
 */
inline math::Complex mobius(const math::Complex &z,
                            const MobiusParams &params) {
  math::Complex num = (params.a * z) + params.b;
  math::Complex den = (params.c * z) + params.d;
  return project_div(num, den);
}

/**
 * @brief Applies a Mobius transformation to a vector.
 * @param v Unit vector to transform.
 * @param params Mobius transformation coefficients.
 * @return The transformed vector.
 * @details Fused stereographic projection, Mobius map and inverse projection
 * over the homogeneous plane coordinate (p : s); the pole is s = 0.
 */
inline math::Vector mobius_transform(const math::Vector &v,
                                     const MobiusParams &params) {
  const auto point = mobius_detail::homogeneous(v, params);
  float n_re = point.n_re, n_im = point.n_im;
  float m_re = point.m_re, m_im = point.m_im;

  float n2 = n_re * n_re + n_im * n_im;
  float m2 = m_re * m_re + m_im * m_im;
  float den = n2 + m2;
  if (!std::isfinite(den)) [[unlikely]] {
    const double x = point.px, z = point.pz, w = point.s;
    const double nr = params.a.re * x - params.a.im * z + params.b.re * w;
    const double ni = params.a.re * z + params.a.im * x + params.b.im * w;
    const double mr = params.c.re * x - params.c.im * z + params.d.re * w;
    const double mi = params.c.re * z + params.c.im * x + params.d.im * w;
    const double n = nr * nr + ni * ni;
    const double m = mr * mr + mi * mi;
    const double inv = 1.0 / (n + m);
    return {static_cast<float>(2.0 * (nr * mr + ni * mi) * inv),
            static_cast<float>((n - m) * inv),
            static_cast<float>(2.0 * (ni * mr - nr * mi) * inv)};
  }
  if (den < MOBIUS_POLE_EPS) {
    const float peak =
        fmaxf(fmaxf(fabsf(n_re), fabsf(n_im)), fmaxf(fabsf(m_re), fabsf(m_im)));
    if (peak == 0.0f)
      return math::Vector(0.0f, 1.0f, 0.0f);
    n_re /= peak;
    n_im /= peak;
    m_re /= peak;
    m_im /= peak;
    n2 = n_re * n_re + n_im * n_im;
    m2 = m_re * m_re + m_im * m_im;
    den = n2 + m2;
  }

  const float inv = 1.0f / den;
  return math::Vector(2.0f * (n_re * m_re + n_im * m_im) * inv, (n2 - m2) * inv,
                      2.0f * (n_im * m_re - n_re * m_im) * inv);
}

/**
 * @brief Factor by which a Mobius transformation stretches arcs on the unit
 *        sphere.
 * @param v Unit input point.
 * @param params Mobius transformation coefficients.
 * @pre Fourth powers of nonzero coefficient components must stay in the
 *      normal float range.
 * @return The map's local length scale at @p v.
 * @details Over the homogeneous coordinate (p : s) that mobius_transform()
 * maps to (n : m), the factor is `|ad - bc| (|p|^2 + |s|^2) / (|n|^2 + |m|^2)`.
 */
HS_HOT_INLINE inline float mobius_stretch(const math::Vector &v,
                                          const MobiusParams &params) {
  const auto [px, pz, s, n_re, n_im, m_re, m_im] =
      mobius_detail::homogeneous(v, params);
  const math::Complex det = params.a * params.d - params.b * params.c;
  return sqrtf(det.re * det.re + det.im * det.im) *
         (px * px + pz * pz + s * s) /
         (n_re * n_re + n_im * n_im + m_re * m_re + m_im * m_im);
}

/**
 * @brief Applies a gnomonic Mobius transformation to a vector.
 * @param v Unit vector to transform.
 * @param params Mobius transformation coefficients.
 * @return The transformed vector.
 * @details Projects to the gnomonic plane, applies the Mobius map, then
 * projects back to the hemisphere selected by the sign of v.y.
 */
inline math::Vector gnomonic_mobius_transform(const math::Vector &v,
                                              const MobiusParams &params) {
  math::Complex z = projections::gnomonic(v);
  math::Complex w = mobius(z, params);
  // copysignf keys on the sign bit, matching gnomonic's divisor floor for
  // v.y == -0.0f.
  return projections::inv_gnomonic(w, copysignf(1.0f, v.y));
}

} // namespace math
