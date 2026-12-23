/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file rotation_interpolation.h @brief Spherical interpolation of directions and rotations. */

#include "core/math/periodic.h"
#include "core/math/rotation_math.h"

namespace math {

/**
 * @brief Normalized linear interpolation between two directions.
 * @param a Starting direction.
 * @param b Ending direction.
 * @param t Interpolation factor (0.0 to 1.0).
 * @return The renormalized blend, or `a` when the blend's squared length falls
 *         below math::EPS_BLEND_LEN_SQ.
 */
inline Vector nlerp_unit(const Vector &a, const Vector &b, float t) {
  const Vector mixed(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t,
                     a.z + (b.z - a.z) * t);
  const float length_sq =
      mixed.x * mixed.x + mixed.y * mixed.y + mixed.z * mixed.z;
  if (length_sq < math::EPS_BLEND_LEN_SQ)
    return a;
  const float inv_length = 1.0f / sqrtf(length_sq);
  return Vector(mixed.x * inv_length, mixed.y * inv_length,
                mixed.z * inv_length);
}

/**
 * @brief Approximate spherical interpolation between two vectors.
 * @note Uses approximate arccosine and Bhaskara sine weights, followed by
 * normalization; intermediate angular speed is approximate.
 * @param v1 Starting vector.
 * @param v2 Ending vector.
 * @param t Interpolation factor (0.0 to 1.0).
 * @pre Both endpoints are unit length, checked in audit builds.
 * @return The interpolated unit vector.
 */
inline Vector slerp(const Vector &v1, const Vector &v2, float t) {
  // Negated compare: a NaN endpoint passes and traps in normalized() below with
  // its own diagnostic instead of aborting on a unit-length report.
  HS_AUDIT_CHECK(!(std::fabs(dot(v1, v1) - 1.0f) > math::EPS_UNIT_VEC_SQ));
  HS_AUDIT_CHECK(!(std::fabs(dot(v2, v2) - 1.0f) > math::EPS_UNIT_VEC_SQ));
  float d = hs::clamp(dot(v1, v2), -1.0f, 1.0f);
  // Near-parallel: lerp to avoid NaN. Branch thresholds are TOLERANCE-scale.
  if (d > 1.0f - math::TOLERANCE) {
    return (v1 + (v2 - v1) * t).normalized();
  }
  if (d < -1.0f + math::TOLERANCE) {
    const Vector sum = v1 + v2;
    const Vector tangent = sum - v1 * dot(v1, sum);
    const float length_sq = dot(tangent, tangent);
    if (length_sq >= math::EPS_BLEND_LEN_SQ) {
      const float length = sqrtf(length_sq);
      const float angle = t * atan2f(length, d);
      return (cosf(angle) * v1 + (sinf(angle) / length) * tangent).normalized();
    }
    const Vector axis = -perpendicular_axis(v1);
    return rotate(v1, make_rotation(axis, t * PI_F));
  }
  float theta = fast_acos(d);
  // The 1/sinθ factor cancels under the final normalize().
  float s1 = fast_sinf((1 - t) * theta);
  float s2 = fast_sinf(t * theta);
  return ((s1 * v1) + (s2 * v2)).normalized();
}

/**
 * @brief A slerp arc between two unit quaternions, prepared once and sampled
 * at any number of fractions.
 */
struct SlerpArc {
  Quaternion from;    ///< Start orientation, sign-adjusted onto the arc.
  Quaternion to;      ///< End orientation.
  float theta = 0.0f; ///< Arc angle, or zero for normalized linear sampling.
  float sine = 1.0f;  ///< Sine of the arc angle.

  /**
   * @brief Prepares the shortest arc between unit orientations.
   * @param a Start unit orientation.
   * @param b End unit orientation.
   */
  __attribute__((always_inline)) SlerpArc(const Quaternion &a,
                                          const Quaternion &b)
      : from(a), to(b) {
    HS_AUDIT_CHECK(!(std::fabs(dot(a, a) - 1.0f) > math::EPS_UNIT_QUAT_SQ));
    HS_AUDIT_CHECK(!(std::fabs(dot(b, b) - 1.0f) > math::EPS_UNIT_QUAT_SQ));
    float d = dot(a, b);
    if (d < 0.0f) {
      from = -from;
      d = -d;
    }
    prepare(d);
  }

  /**
   * @brief Prepares the arc from @p a to @p b, with @p a already on it.
   * @param a Start unit orientation.
   * @param b End unit orientation.
   * @param d `dot(a, b)`.
   */
  SlerpArc(const Quaternion &a, const Quaternion &b, float d) : from(a), to(b) {
    prepare(d);
  }

  /**
   * @brief Samples the arc.
   * @param t Fraction of the arc, 0 at `from` and 1 at `to`.
   * @return The unit orientation at @p t.
   */
  __attribute__((always_inline)) Quaternion sample(float t) const {
    if (theta == 0.0f)
      return (from + t * (to - from)).normalized();
    const float s1 = sinf((1.0f - t) * theta) / sine;
    const float s2 = sinf(t * theta) / sine;
    return ((s1 * from) + (s2 * to)).normalized();
  }

private:
  /**
   * @brief Sets the arc trigonometry unless the endpoints are near-parallel.
   * @param d `dot(from, to)`.
   */
  __attribute__((always_inline)) void prepare(float d) {
    if (d <= 1.0f - math::TOLERANCE) {
      theta = acosf(hs::clamp(d, -1.0f, 1.0f));
      sine = sinf(theta);
    }
  }
};

/**
 * @brief Spherical Linear Interpolation (SLERP) between two quaternions.
 * @param q1 Starting quaternion.
 * @param q2 Ending quaternion.
 * @param t Interpolation factor (0.0 to 1.0).
 * @param long_way If true, takes the longest path between quaternions.
 * @pre Both endpoints are unit length; a non-unit pair skews `d` and lands the
 * blend on the wrong arc.
 * @return The interpolated unit quaternion.
 */
inline Quaternion slerp(const Quaternion &q1, const Quaternion &q2, float t,
                        bool long_way = false) {
  HS_AUDIT_CHECK(!(std::fabs(dot(q1, q1) - 1.0f) > math::EPS_UNIT_QUAT_SQ));
  HS_AUDIT_CHECK(!(std::fabs(dot(q2, q2) - 1.0f) > math::EPS_UNIT_QUAT_SQ));
  float d = dot(q1, q2);
  Quaternion p(q1);

  // At d == 0 both arcs are 90° on S³; long_way reverses the 180° rotation.
  if ((long_way && d >= 0) || (!long_way && d < 0)) {
    p = -p;
    d = -d;
  }

  if (d < -1.0f + math::TOLERANCE) {
    const Quaternion sum = p + q2;
    const Quaternion tangent = sum - p * dot(p, sum);
    const float length_sq = tangent.squared_magnitude();
    if (length_sq >= math::EPS_BLEND_LEN_SQ) {
      const float length = sqrtf(length_sq);
      const float angle = t * atan2f(length, d);
      return (cosf(angle) * p + (sinf(angle) / length) * tangent).normalized();
    }
    Quaternion n(-p.v.x, p.r, -p.v.z, p.v.y);
    return (cosf(t * PI_F) * p + sinf(t * PI_F) * n).normalized();
  }
  return SlerpArc(p, q2, d).sample(t);
}

/**
 * @brief Scales a rotation delta down to a fraction of its arc.
 * @param delta Full rotation delta.
 * @param amount Fraction of the arc to keep.
 * @pre @p delta is unit length. Audit builds check this for a fractional
 * @p amount.
 * @return @p delta at @p amount of its rotation; identity at 0, @p delta at 1.
 */
HS_HOT_FLASH_MEMBER inline Quaternion
scaled_rotation_delta(const Quaternion &delta, float amount) {
  if (amount == 1.0f)
    return delta;
  if (amount == 0.0f)
    return Quaternion();
  return slerp(Quaternion(), delta, amount);
}

/** @brief Accumulates a fraction of a unit rotation delta.
 * @param delta Unit rotation delta.
 * @param amount Fraction of the rotation to absorb.
 * @param accumulated Rotation accumulated before this delta.
 * @return Normalized rotation after absorbing the scaled delta. */
inline Quaternion absorb_rotation_delta(const Quaternion &delta, float amount,
                                        const Quaternion &accumulated) {
  return (scaled_rotation_delta(delta, amount) * accumulated).normalized();
}

} // namespace math
