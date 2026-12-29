/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file vector.h @brief Cartesian and spherical vector types and snorm16 direction packing. */

#include <cmath>
#include <cstddef>
#include <cstdint>
#include "core/math/math_constants.h"

namespace math {

struct Vector;

/**
 * @brief Represents a point in Spherical Coordinates.
 */
struct Spherical {
  /**
   * @brief Constructs a Spherical coordinate.
   * @param theta Azimuthal angle.
   * @param phi Polar angle.
   */
  Spherical(float theta, float phi) : theta(theta), phi(phi) {}
  /**
   * @brief Constructs a Spherical coordinate from a 3D Vector.
   * @param v The Cartesian vector; its squared length must be finite and at
   *          least EPS_NORMALIZE_SQ. normalize() traps below that threshold.
   * @note Both angles are approximate. Azimuth loses accuracy near either pole.
   */
  explicit Spherical(const Vector &v);

  float theta; /**< Azimuthal angle from +x toward +z (atan2 convention; the
                    (theta, phi) ctor stores any value unchecked). */
  float phi;   /**< Co-latitude from +y, in [0, pi] (0 at +y, pi at -y); the
                    (theta, phi) ctor stores any value unchecked. */
};

/**
 * @brief Represents a 3D Vector in Cartesian coordinates (x, y, z).
 */
struct Vector {
  /**
   * @brief Default constructor (initializes to zero vector).
   */
  constexpr Vector() {}
  /**
   * @brief Constructs a zero vector from a null-pointer tag.
   */
  explicit constexpr Vector(std::nullptr_t) : x(0), y(0), z(0) {}
  /**
   * @brief Constructs a vector with explicit components.
   * @param x X-component.
   * @param y Y-component.
   * @param z Z-component.
   */
  constexpr Vector(float x, float y, float z) : x(x), y(y), z(z) {}
  /**
   * @brief Copy constructor (defaulted, trivial).
   * @param v The vector to copy.
   */
  constexpr Vector(const Vector &v) = default;
  /**
   * @brief Constructs a vector from Spherical coordinates.
   * @param s The spherical coordinate.
   */
  explicit Vector(const Spherical &s)
      : x(sinf(s.phi) * cosf(s.theta)), y(cosf(s.phi)),
        z(sinf(s.phi) * sinf(s.theta)) {}
  /**
   * @brief Builds a unit vector from spherical angles.
   * @param theta Azimuthal angle.
   * @param phi Polar angle.
   * @return Unit vector at (theta, phi).
   */
  static Vector from_spherical(float theta, float phi) {
    return Vector(Spherical(theta, phi));
  }

  /**
   * @brief Copy assignment (defaulted, trivial).
   * @param v The vector to copy from.
   * @return Reference to this vector.
   */
  constexpr Vector &operator=(const Vector &v) = default;

  /**
   * @brief Equality comparison using tolerance.
   * @param v The vector to compare.
   * @return True if components are within TOLERANCE.
   * @note Absolute per-component tolerance: scale-dependent and
   *   non-transitive, so unsuitable for ordering or container keys.
   */
  bool operator==(const Vector &v) const {
    return std::abs(x - v.x) <= TOLERANCE && std::abs(y - v.y) <= TOLERANCE &&
           std::abs(z - v.z) <= TOLERANCE;
  }

  /**
   * @brief Inequality comparison.
   * @param v The vector to compare.
   * @return True if components are not equal within TOLERANCE.
   */
  bool operator!=(const Vector &v) const { return !(*this == v); }

  /**
   * @brief Unary negation operator.
   * @return A new vector with negated components.
   */
  constexpr Vector operator-() const { return Vector(-x, -y, -z); }

  /**
   * @brief Adds another vector component-wise into this vector.
   * @param v_other The vector to add.
   * @return Reference to this vector.
   */
  Vector &operator+=(const Vector &v_other) {
    x += v_other.x;
    y += v_other.y;
    z += v_other.z;
    return *this;
  }
  /**
   * @brief Subtracts another vector component-wise from this vector.
   * @param v_other The vector to subtract.
   * @return Reference to this vector.
   */
  Vector &operator-=(const Vector &v_other) {
    x -= v_other.x;
    y -= v_other.y;
    z -= v_other.z;
    return *this;
  }
  /**
   * @brief Scales this vector by a scalar in place.
   * @param s Scalar multiplier.
   * @return Reference to this vector.
   */
  Vector &operator*=(float s) {
    x *= s;
    y *= s;
    z *= s;
    return *this;
  }
  /**
   * @brief Divides this vector by a scalar in place.
   * @param s Scalar divisor; a zero yields the same +-Inf/NaN operator/(Vector,
   *          float) does, guarded only by an audit check.
   * @return Reference to this vector.
   */
  Vector &operator/=(float s) {
    HS_AUDIT_CHECK(s != 0.0f);
    x /= s;
    y /= s;
    z /= s;
    return *this;
  }

  /**
   * @brief Calculates the magnitude (length) of the vector.
   * @return The magnitude.
   */
  [[nodiscard]] __attribute__((always_inline)) float length() const {
    return sqrtf(x * x + y * y + z * z);
  }

  /**
   * @brief Alias for length().
   * @return The magnitude (length) of the vector.
   */
  [[nodiscard]] float magnitude() const { return length(); }

  /**
   * @brief Normalizes the vector in place (scales to unit length).
   * @pre The squared length is finite and at least EPS_NORMALIZE_SQ.
   */
  void normalize() {
    float m2 = x * x + y * y + z * z;
    HS_CHECK(m2 >= EPS_NORMALIZE_SQ, "Vector::normalize: degenerate");
    float m = sqrtf(m2);
    x = x / m;
    y = y / m;
    z = z / m;
  }

  /**
   * @brief Returns a unit-length copy without mutating `this`.
   * @pre The squared length is finite and at least EPS_NORMALIZE_SQ.
   * @return A unit-length vector in the same direction.
   * @details Use normalized_or() for degenerate vectors.
   */
  [[nodiscard]] __attribute__((always_inline)) Vector normalized() const {
    float m2 = x * x + y * y + z * z;
    HS_CHECK(m2 >= EPS_NORMALIZE_SQ, "Vector::normalized: degenerate");
    float m = sqrtf(m2);
    return Vector(x / m, y / m, z / m);
  }

  float x = 0; /**< X-component. */
  float y = 0; /**< Y-component. */
  float z = 0; /**< Z-component. */
};

/**
 * @brief Vector addition.
 * @param v1 First vector.
 * @param v2 Second vector.
 * @return The resulting vector.
 */
__attribute__((always_inline)) constexpr Vector operator+(const Vector &v1,
                                                          const Vector &v2) {
  return Vector(v1.x + v2.x, v1.y + v2.y, v1.z + v2.z);
}

/**
 * @brief Vector subtraction.
 * @param v1 First vector.
 * @param v2 Second vector.
 * @return The resulting vector.
 */
__attribute__((always_inline)) constexpr Vector operator-(const Vector &v1,
                                                          const Vector &v2) {
  return Vector(v1.x - v2.x, v1.y - v2.y, v1.z - v2.z);
}

/**
 * @brief Scalar multiplication (vector * scalar).
 * @param v Vector.
 * @param s Scalar.
 * @return The resulting vector.
 */
__attribute__((always_inline)) constexpr Vector operator*(const Vector &v,
                                                          float s) {
  return Vector(s * v.x, s * v.y, s * v.z);
}

/**
 * @brief Scalar multiplication (scalar * vector).
 * @param s Scalar.
 * @param v Vector.
 * @return The resulting vector.
 */
constexpr Vector operator*(float s, const Vector &v) { return v * s; }

/**
 * @brief Scalar division of a vector.
 * @param v Vector.
 * @param s Scalar; a zero divisor is guarded only by an audit check.
 * @return The resulting vector.
 */
constexpr Vector operator/(const Vector &v, float s) {
  HS_AUDIT_CHECK(s != 0.0f);
  return Vector(v.x / s, v.y / s, v.z / s);
}

/** @brief Exact component equality of two vectors.
 * @param a First vector.
 * @param b Second vector.
 * @return Whether every component compares equal. */
HS_HOT_INLINE constexpr bool exact_same(const Vector &a, const Vector &b) {
  return a.x == b.x && a.y == b.y && a.z == b.z;
}

/**
 * @brief Whether every component of a vector is finite.
 * @param v Vector to test.
 * @return False if any component is infinite or NaN.
 */
HS_HOT_INLINE inline bool finite(const Vector &v) {
  return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
}

/**
 * @brief Normalizes a direction, computing a fallback only for degenerate input.
 * @tparam Fallback Callable returning a direction.
 * @param v Vector with finite squared length.
 * @param fallback Computes the substitute direction.
 * @return Unit direction or the fallback result.
 */
template <typename Fallback>
[[nodiscard]] __attribute__((always_inline)) inline Vector
normalized_or_else(const Vector &v, Fallback fallback) {
  float m2 = v.x * v.x + v.y * v.y + v.z * v.z;
  if (m2 < EPS_NORMALIZE_SQ) {
    return fallback();
  }
  float m = sqrtf(m2);
  return Vector(v.x / m, v.y / m, v.z / m);
}

/**
 * @brief Normalizes, returning `fallback` when the vector is degenerate (zero
 * length) instead of trapping.
 * @param v The vector to normalize.
 * @pre The squared length of @p v is finite.
 * @param fallback Direction returned when `v` has near-zero length.
 * @return A unit-length copy of `v`, or `fallback` if `v` is degenerate.
 */
[[nodiscard]] __attribute__((always_inline)) inline Vector
normalized_or(const Vector &v, const Vector &fallback) {
  return normalized_or_else(v, [&] { return fallback; });
}

/**
 * @brief Folds lower-hemisphere octahedral coordinates in either direction.
 * @param[in,out] x First coordinate.
 * @param[in,out] y Second coordinate.
 */
__attribute__((always_inline)) inline void octahedral_fold(float &x, float &y) {
  const float old_x = x;
  x = (1.0f - fabsf(y)) * copysignf(1.0f, old_x);
  y = (1.0f - fabsf(old_x)) * copysignf(1.0f, y);
}

/**
 * @brief Encodes a direction as octahedral coordinates.
 * @param v Nonzero direction with finite L1 norm.
 * @param[out] x First coordinate in [-1, 1].
 * @param[out] y Second coordinate in [-1, 1].
 */
__attribute__((always_inline)) inline void
octahedral_encode(const Vector &v, float &x, float &y) {
  const float inv = 1.0f / (fabsf(v.x) + fabsf(v.y) + fabsf(v.z));
  x = v.x * inv;
  y = v.y * inv;
  if (v.z < 0.0f)
    octahedral_fold(x, y);
}

/**
 * @brief Decodes an octahedral direction.
 * @param x First coordinate in [-1, 1].
 * @param y Second coordinate in [-1, 1].
 * @return Unit direction.
 */
__attribute__((always_inline)) inline Vector octahedral_decode(float x,
                                                               float y) {
  const float z = 1.0f - fabsf(x) - fabsf(y);
  if (z < 0.0f)
    octahedral_fold(x, y);
  return Vector(x, y, z).normalized();
}

/**
 * @brief A unit-sphere direction packed into three snorm16 components.
 * @details Components are clamped to [-1, 1] and quantized on encode (max
 * chord ~2.6e-5), so a decoded value is near-unit rather than unit.
 */
struct Snorm3 {
  int16_t x; /**< X-component, snorm16. */
  int16_t y; /**< Y-component, snorm16. */
  int16_t z; /**< Z-component, snorm16. */

  static constexpr float SCALE = 32767.0f;         /**< Unit -> snorm16. */
  static constexpr float INV_SCALE = 1.0f / SCALE; /**< snorm16 -> unit. */

  /**
   * @brief Packs a direction, clamping each component to [-1, 1].
   * @param v The direction to pack.
   * @return The snorm16 triple.
   */
  static Snorm3 encode(const Vector &v) {
    return {quantize(v.x), quantize(v.y), quantize(v.z)};
  }

  /**
   * @brief Unpacks to a near-unit direction.
   * @return The decoded direction.
   */
  Vector decode() const {
    return Vector(x * INV_SCALE, y * INV_SCALE, z * INV_SCALE);
  }

private:
  __attribute__((always_inline)) static int16_t quantize(float c) {
    return static_cast<int16_t>(roundf(hs::clamp(c, -1.0f, 1.0f) * SCALE));
  }
};

} // namespace math
