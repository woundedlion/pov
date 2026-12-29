/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file 4dmath.h
 * @brief Four-dimensional linear algebra: the Vec4 point, the Mat4 transform,
 *        and the plane rotation that composes a 4D orientation.
 */

#include <cmath>
#include "core/platform/platform.h"

namespace math {

/** @brief Component count of the four-dimensional primitives. */
inline constexpr int VEC4_DIMENSIONS = 4;

/**
 * @brief A point or direction in four dimensions.
 */
struct Vec4 {
  float v[VEC4_DIMENSIONS]{}; ///< Components x, y, z, w.

  /** @brief Compares components exactly.
   * @return True when all corresponding components are equal. NaNs compare unequal. */
  bool operator==(const Vec4 &) const = default;

  /**
   * @brief Mutable component access.
   * @param index Component index in [0, VEC4_DIMENSIONS).
   * @return Reference to the component.
   */
  constexpr float &operator[](int index) { return v[index]; }
  /**
   * @brief Component read.
   * @param index Component index in [0, VEC4_DIMENSIONS).
   * @return The component value.
   */
  constexpr float operator[](int index) const { return v[index]; }
};

/** @brief Euclidean length of a four-dimensional vector.
 * @param p Vector.
 * @return Length of p. */
inline float magnitude(const Vec4 &p) {
  float squared = 0.0f;
  for (float component : p.v)
    squared += component * component;
  return sqrtf(squared);
}

/**
 * @brief A 4x4 matrix in row-major order, applied to Vec4 on the left.
 */
struct Mat4 {
  float m[VEC4_DIMENSIONS][VEC4_DIMENSIONS]{}; ///< Elements as m[row][col].

  /**
   * @brief The identity transform.
   * @return The identity matrix.
   */
  static constexpr Mat4 identity() {
    Mat4 result;
    for (int i = 0; i < VEC4_DIMENSIONS; ++i)
      result.m[i][i] = 1.0f;
    return result;
  }

  /**
   * @brief Transforms a Vec4 by this matrix.
   * @param input Vector to transform.
   * @return This matrix times `input`.
   */
  __attribute__((always_inline)) Vec4 apply(const Vec4 &input) const {
    return {{m[0][0] * input[0] + m[0][1] * input[1] + m[0][2] * input[2] +
                 m[0][3] * input[3],
             m[1][0] * input[0] + m[1][1] * input[1] + m[1][2] * input[2] +
                 m[1][3] * input[3],
             m[2][0] * input[0] + m[2][1] * input[1] + m[2][2] * input[2] +
                 m[2][3] * input[3],
             m[3][0] * input[0] + m[3][1] * input[1] + m[3][2] * input[2] +
                 m[3][3] * input[3]}};
  }
};

/**
 * @brief Left-multiplies `matrix` by a rotation of `angle` in the (a, b)
 *   coordinate plane.
 * @details Four dimensions have six such planes; composing rotations in them
 *   builds an arbitrary 4D orientation the way axis rotations build a 3D one.
 * @param matrix Transform to rotate in place.
 * @param a First plane axis, in [0, VEC4_DIMENSIONS).
 * @param b Second plane axis, in [0, VEC4_DIMENSIONS), distinct from `a`.
 * @param angle Rotation angle in radians.
 */
HS_FLASH_MEMBER inline void rotate_plane(Mat4 &matrix, int a, int b,
                                         float angle) {
  HS_CHECK(a >= 0 && a < VEC4_DIMENSIONS && b >= 0 && b < VEC4_DIMENSIONS &&
               a != b,
           "rotate_plane: (%d, %d) is not a coordinate plane", a, b);
  const float c = cosf(angle);
  const float s = sinf(angle);
  for (int column = 0; column < VEC4_DIMENSIONS; ++column) {
    const float av = matrix.m[a][column];
    const float bv = matrix.m[b][column];
    matrix.m[a][column] = c * av - s * bv;
    matrix.m[b][column] = s * av + c * bv;
  }
}

} // namespace math
