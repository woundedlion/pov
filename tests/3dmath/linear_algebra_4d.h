/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Four-dimensional matrix and plane rotation tests. */

#include <array>

#include "core/math/4dmath.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

namespace hs_test::math3d_tests {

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

} // namespace hs_test::math3d_tests
