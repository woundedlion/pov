/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file rotation_math.h @brief Vector and quaternion arithmetic and rotation construction. */

#include <limits>
#include "core/math/quaternion_complex.h"
#include "core/math/scalar_kernels.h"

namespace math {

/**
 * @brief Rotates a vector by a unit quaternion.
 * @details Expanded q*v*conj(q): t = 2 (q.v x v), v + q.r t + q.v x t. The
 * doubling is applied to q.v, which is exact.
 * @param v The vector to rotate.
 * @param q The unit rotation quaternion.
 * @return The rotated vector.
 */
__attribute__((always_inline)) inline Vector rotate(const Vector &v,
                                                    const Quaternion &q) {
  const float qr = q.r, qx = q.v.x, qy = q.v.y, qz = q.v.z;
  const float x2 = qx + qx, y2 = qy + qy, z2 = qz + qz;
  const float tx = y2 * v.z - z2 * v.y;
  const float ty = z2 * v.x - x2 * v.z;
  const float tz = x2 * v.y - y2 * v.x;
  return Vector(v.x + qr * tx + (qy * tz - qz * ty),
                v.y + qr * ty + (qz * tx - qx * tz),
                v.z + qr * tz + (qx * ty - qy * tx));
}

/**
 * @brief Calculates the dot product of two vectors.
 * @param v1 First vector.
 * @param v2 Second vector.
 * @return The dot product (scalar).
 */
__attribute__((always_inline)) constexpr float dot(const Vector &v1,
                                                   const Vector &v2) {
  return (v1.x * v2.x) + (v1.y * v2.y) + (v1.z * v2.z);
}

/**
 * @brief Calculates the cross product of two vectors.
 * @param v1 First vector.
 * @param v2 Second vector.
 * @return The cross product vector.
 */
__attribute__((always_inline)) constexpr Vector cross(const Vector &v1,
                                                      const Vector &v2) {
  return Vector(v1.y * v2.z - v1.z * v2.y, v1.z * v2.x - v1.x * v2.z,
                v1.x * v2.y - v1.y * v2.x);
}

/// Direction relative to a right-handed rotation.
enum class AxisRotation {
  FORWARD, ///< Apply the supplied angle.
  INVERSE  ///< Apply the negative of the supplied angle.
};

/** @brief Rotates a vector about a unit axis.
 * @tparam Direction Whether to apply the right-handed rotation or its inverse.
 * @param v Vector to rotate.
 * @param unit_axis Unit rotation axis.
 * @param cosine Cosine of the angle.
 * @param sine Sine of the signed angle.
 * @return Rotated vector. */
template <AxisRotation Direction = AxisRotation::FORWARD>
__attribute__((always_inline)) constexpr Vector
rotate_about_axis(const Vector &v, const Vector &unit_axis, float cosine,
                  float sine) {
  const float projection = dot(unit_axis, v);
  const Vector transverse = cross(unit_axis, v);
  const Vector rotated = Direction == AxisRotation::INVERSE
                             ? v * cosine - transverse * sine
                             : v * cosine + transverse * sine;
  return rotated + unit_axis * (projection * (1.0f - cosine));
}

/**
 * @brief Normalizes a vector with `constexpr_sqrt`.
 * @param v Nonzero vector.
 * @return v / |v|.
 */
constexpr Vector constexpr_normalized(const Vector &v) {
  return v / constexpr_sqrt(dot(v, v));
}

/**
 * @brief A unit quaternion expanded to its 3x3 rotation matrix.
 * @details Amortizes the quaternion sandwich over many vectors sharing one
 *          orientation: build once, then apply is three dot products.
 */
struct RotationMatrix {
  /// First matrix row; rotating v yields (dot(r0, v), dot(r1, v), dot(r2, v)).
  Vector r0;
  Vector r1; ///< Second matrix row.
  Vector r2; ///< Third matrix row.

  /** @brief The identity rotation. */
  RotationMatrix()
      : r0(1.0f, 0.0f, 0.0f), r1(0.0f, 1.0f, 0.0f), r2(0.0f, 0.0f, 1.0f) {}

  /**
   * @brief Expands a unit quaternion into its rows.
   * @param q The unit rotation quaternion.
   * @pre `q` is unit magnitude; a non-unit q distorts the transform and the error is
   *      baked into every vector the cached object goes on to rotate.
   */
  explicit RotationMatrix(const Quaternion &q) {
    HS_AUDIT_CHECK(
        !(std::fabs(q.squared_magnitude() - 1.0f) > EPS_UNIT_QUAT_SQ));
    const float qr = q.r, qx = q.v.x, qy = q.v.y, qz = q.v.z;
    const float x2 = qx + qx, y2 = qy + qy, z2 = qz + qz;
    const float xx = qx * x2, yy = qy * y2, zz = qz * z2;
    const float xy = qx * y2, xz = qx * z2, yz = qy * z2;
    const float rx = qr * x2, ry = qr * y2, rz = qr * z2;
    r0 = Vector(1.0f - (yy + zz), xy - rz, xz + ry);
    r1 = Vector(xy + rz, 1.0f - (xx + zz), yz - rx);
    r2 = Vector(xz - ry, yz + rx, 1.0f - (xx + yy));
  }

  /**
   * @brief Rotates a vector by the stored orientation.
   * @param v The vector to rotate.
   * @return The rotated vector.
   */
  __attribute__((always_inline)) Vector apply(const Vector &v) const {
    return Vector(dot(r0, v), dot(r1, v), dot(r2, v));
  }

  /**
   * @brief Applies the inverse rotation using the matrix transpose.
   * @param v The vector to rotate.
   * @return The vector in the original orientation.
   */
  __attribute__((always_inline)) Vector apply_inverse(const Vector &v) const {
    return r0 * v.x + r1 * v.y + r2 * v.z;
  }
};

/**
 * @brief Maps vectors from one world orientation into another.
 * @param from Orientation the input vectors have already passed through.
 * @param to Destination orientation.
 * @return `to` times the transpose of `from`.
 */
inline RotationMatrix rotation_between(const RotationMatrix &from,
                                       const RotationMatrix &to) {
  RotationMatrix result;
  result.r0 = {dot(to.r0, from.r0), dot(to.r0, from.r1), dot(to.r0, from.r2)};
  result.r1 = {dot(to.r1, from.r0), dot(to.r1, from.r1), dot(to.r1, from.r2)};
  result.r2 = {dot(to.r2, from.r0), dot(to.r2, from.r1), dot(to.r2, from.r2)};
  return result;
}

/**
 * @brief Calculates the square of the Euclidean distance between two vectors.
 * Useful for efficient comparisons without square root.
 * @param a First vector.
 * @param b Second vector.
 * @return The distance squared (scalar).
 */
constexpr float distance_squared(const Vector &a, const Vector &b) {
  float dx = b.x - a.x;
  float dy = b.y - a.y;
  float dz = b.z - a.z;
  return dx * dx + dy * dy + dz * dz;
}

/**
 * @brief Calculates the Euclidean distance between two vectors.
 * @param a First vector.
 * @param b Second vector.
 * @return The distance (scalar).
 */
inline float distance_between(const Vector &a, const Vector &b) {
  return sqrtf(distance_squared(a, b));
}

/**
 * @brief Calculates the angle between two vectors.
 * @param v1 First vector.
 * @param v2 Second vector.
 * @return The approximate angle in radians.
 * @note `fast_acos` contributes up to `FAST_ACOS_PEAK_ERROR` radians of error.
 * Rounding in the normalized dot product can collapse small angles to zero.
 * @note Traps unless both squared lengths are at least EPS_LEN_SQ, a
 * stricter floor than normalized()'s.
 */
inline float angle_between(const Vector &v1, const Vector &v2) {
  float m1 = dot(v1, v1);
  float m2 = dot(v2, v2);
  HS_CHECK(m1 >= EPS_LEN_SQ && m2 >= EPS_LEN_SQ,
           "angle_between: degenerate vector");
  const float product = m1 * m2;
  float d;
  if (product > std::numeric_limits<float>::max()) [[unlikely]] {
    const auto scaled = [](const Vector &v) {
      return v / fmaxf(fmaxf(fabsf(v.x), fabsf(v.y)), fabsf(v.z));
    };
    const auto a = scaled(v1), b = scaled(v2);
    d = dot(a, b) / sqrtf(dot(a, a) * dot(b, b));
  } else {
    d = dot(v1, v2) / sqrtf(product);
  }
  return fast_acos(d);
}

/**
 * @brief Creates a rotation quaternion from an axis and an angle.
 * @param axis The rotation axis (must be a non-zero unit vector).
 * @param theta The angle of rotation in radians.
 * @return The resulting unit rotation quaternion.
 * @pre `axis` is unit length. A zero axis traps at `theta = pi`; a non-unit
 *      axis does not trap, but the realized rotation angle is not `theta`.
 */
inline Quaternion make_rotation(const Vector &axis, float theta) {
  return Quaternion(cosf(theta / 2), sinf(theta / 2) * axis).normalized();
}

/**
 * @brief Returns +X, or +Y when @p v is near-parallel to +X.
 * @param v Vector to find a well-conditioned reference axis for.
 * @return +X unless @p v is near-parallel to it, in which case +Y.
 * @details Seed for building a cross-product frame around @p v.
 */
inline Vector least_parallel_axis(const Vector &v) {
  constexpr float K = COS_AXIS_PARALLEL;
  const float squared = dot(v, v);
  if (squared < 0x1p-125f || squared > std::numeric_limits<float>::max())
      [[unlikely]] {
    const float scale = fmaxf(fabsf(v.x), fmaxf(fabsf(v.y), fabsf(v.z)));
    if (scale == 0.0f)
      return Vector(1, 0, 0);
    const Vector scaled(v.x / scale, v.y / scale, v.z / scale);
    return scaled.x * scaled.x > K * K * dot(scaled, scaled) ? Vector(0, 1, 0)
                                                             : Vector(1, 0, 0);
  }
  return v.x * v.x > K * K * squared ? Vector(0, 1, 0) : Vector(1, 0, 0);
}

/**
 * @brief Returns a unit vector perpendicular to @p v.
 * @param v Nonzero vector to find a perpendicular for; need not be unit.
 * @pre The cross product with least_parallel_axis(v) must have squared
 * magnitude at least EPS_NORMALIZE_SQ.
 * @return cross(v, least_parallel_axis(v)), normalized.
 * @details Which perpendicular is unspecified.
 */
inline Vector perpendicular_axis(const Vector &v) {
  return cross(v, least_parallel_axis(v)).normalized();
}

/**
 * @brief Creates a rotation quaternion to rotate from one vector to another.
 * @param from The source vector (must be unit vector).
 * @param to The destination vector (must be unit vector).
 * @return The resulting unit rotation quaternion.
 * @details Half-vector form q = (1 + d, cross(from, to)) normalized, subject to
 * floating-point rounding and underflow. The antiparallel case (|cross|² below
 * EPS_ANTIPARALLEL_SQ) synthesizes a stable perpendicular axis and rotates by π.
 */
inline Quaternion make_rotation(const Vector &from, const Vector &to) {
  HS_CHECK(std::abs(dot(from, from) - 1.0f) < EPS_UNIT_VEC_SQ &&
               std::abs(dot(to, to) - 1.0f) < EPS_UNIT_VEC_SQ,
           "make_rotation(from, to): inputs must be unit vectors");
  float d = dot(from, to);
  Vector axis = cross(from, to);

  // Antiparallel (180°): seed the cross with least_parallel_axis(from) so the
  // axis we normalize through stays well-conditioned. Keyed on |cross|², not d:
  // d's ~1e-7 absolute error near -1 exceeds the crossover, so a raw-dot gate
  // misses exact antipodes whose float dot rounds above -1.
  if (d < 0.0f && dot(axis, axis) < EPS_ANTIPARALLEL_SQ)
    return make_rotation(-perpendicular_axis(from), PI_F);

  // |q|² = (1 + d)² + |cross|² >= EPS_ANTIPARALLEL_SQ, so normalized() is safe.
  return Quaternion(1.0f + d, axis).normalized();
}

/**
 * @brief Shepperd's method over the columns of a rotation matrix.
 * @tparam Sqrt Callable `float(float)`.
 * @param cx Image of the body +X axis (must be unit).
 * @param cy Image of the body +Y axis (must be unit, orthogonal to cx).
 * @param cz Image of the body +Z axis (must be unit, = cross(cx, cy)).
 * @param square_root Square root to evaluate with.
 * @return The rotation quaternion, unit up to rounding.
 */
template <typename Sqrt>
__attribute__((always_inline)) constexpr Quaternion
shepperd_quaternion(const Vector &cx, const Vector &cy, const Vector &cz,
                    Sqrt square_root) {
  // mIJ is row I, col J of the rotation matrix (column = image of a body axis).
  const float m00 = cx.x, m10 = cx.y, m20 = cx.z;
  const float m01 = cy.x, m11 = cy.y, m21 = cy.z;
  const float m02 = cz.x, m12 = cz.y, m22 = cz.z;
  const float trace = m00 + m11 + m22;
  Quaternion q;
  if (trace > 0.0f) {
    float s = square_root(trace + 1.0f) * 2.0f; // s = 4 * q.r
    q.r = 0.25f * s;
    q.v.x = (m21 - m12) / s;
    q.v.y = (m02 - m20) / s;
    q.v.z = (m10 - m01) / s;
  } else if (m00 > m11 && m00 > m22) {
    float s = square_root(1.0f + m00 - m11 - m22) * 2.0f; // s = 4 * q.v.x
    q.r = (m21 - m12) / s;
    q.v.x = 0.25f * s;
    q.v.y = (m01 + m10) / s;
    q.v.z = (m02 + m20) / s;
  } else if (m11 > m22) {
    float s = square_root(1.0f + m11 - m00 - m22) * 2.0f; // s = 4 * q.v.y
    q.r = (m02 - m20) / s;
    q.v.x = (m01 + m10) / s;
    q.v.y = 0.25f * s;
    q.v.z = (m12 + m21) / s;
  } else {
    float s = square_root(1.0f + m22 - m00 - m11) * 2.0f; // s = 4 * q.v.z
    q.r = (m10 - m01) / s;
    q.v.x = (m02 + m20) / s;
    q.v.y = (m12 + m21) / s;
    q.v.z = 0.25f * s;
  }
  return q;
}

/**
 * @brief Builds the unit rotation quaternion whose columns are the given
 * orthonormal axes.
 * @param cx Image of the body +X axis (must be unit).
 * @param cy Image of the body +Y axis (must be unit, orthogonal to cx).
 * @param cz Image of the body +Z axis (must be unit, = cross(cx, cy)).
 * @return The unit quaternion q with rotate(X_AXIS, q) == cx, etc.
 * @details Uses Shepperd's method; the component it divides by has magnitude at
 * least 1/2. Orthonormality is an unchecked caller precondition; degenerate
 * inputs need not trap.
 */
inline Quaternion quaternion_from_basis(const Vector &cx, const Vector &cy,
                                        const Vector &cz) {
  return shepperd_quaternion(cx, cy, cz, [](float x) { return sqrtf(x); })
      .normalized();
}

} // namespace math
