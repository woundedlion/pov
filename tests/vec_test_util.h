/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Vector, quaternion and complex reference calculations and assertions. */

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstring>
#include <limits>
#include <span>
#include <utility>

#include "core/math/3dmath.h"
#include "core/math/lenses.h"
#include "core/math/mobius.h"
#include "core/math/reflection_group.h"
#include "core/math/spherical.h"
#include "tests/test_harness.h"

namespace hs_test {

/** @brief Closest point in a set. */
struct NearestPoint {
  size_t index;   ///< First minimizing index.
  float distance; ///< Euclidean distance to the query.
};

/** @brief Finds the nearest point by exhaustive search.
 * @param query Reference position.
 * @param points Candidate positions.
 * @return First closest point, or the span size and infinity if none is finite. */
inline NearestPoint nearest_point(const math::Vector &query,
                                  std::span<const math::Vector> points) {
  size_t index = points.size();
  float best_sq = std::numeric_limits<float>::infinity();
  for (size_t i = 0; i < points.size(); ++i) {
    const float d = math::distance_squared(query, points[i]);
    if (d < best_sq) {
      best_sq = d;
      index = i;
    }
  }
  return {index, std::sqrt(best_sq)};
}

/** @brief Builds a Y-up unit vector from spherical coordinates.
 * @param latitude Elevation in radians.
 * @param longitude Azimuth in radians from +X toward +Z.
 * @return Direction on the unit sphere. */
inline math::Vector latitude_direction(float latitude, float longitude) {
  const float radius = cosf(latitude);
  return math::Vector(radius * cosf(longitude), sinf(latitude),
                      radius * sinf(longitude));
}

/** @brief Cube-face direction before normalization.
 * @param face Index in +X, -X, +Y, -Y, +Z, -Z order.
 * @param u,v Coordinates on the face.
 * @return Point on the cube. */
inline math::Vector cube_face_reference(int face, float u, float v) {
  const math::Vector directions[] = {{1, v, u},   {-1, v, -u}, {u, 1, v},
                                     {u, -1, -v}, {u, v, 1},   {-u, v, -1}};
  return directions[face];
}

/** @brief Independent double-precision reduced Legendre recurrence.
 * @param l Harmonic degree.
 * @param m Harmonic order.
 * @param y Cosine of the polar angle.
 * @return Reduced polynomial and its derivative with respect to y. */
inline std::pair<double, double> reduced_legendre_reference(int l, int m,
                                                            double y) {
  double previous = 0, value = 1, previous_derivative = 0, derivative = 0;
  for (int degree = m; degree < l; ++degree) {
    const double next =
        ((2 * degree + 1) * y * value - (degree + m) * previous) /
        (degree + 1 - m);
    const double next_derivative =
        ((2 * degree + 1) * (value + y * derivative) -
         (degree + m) * previous_derivative) /
        (degree + 1 - m);
    previous = value;
    value = next;
    previous_derivative = derivative;
    derivative = next_derivative;
  }
  return {value, derivative};
}

namespace reference3d {

/// Cartesian point for double-precision geometry oracles.
using Point = std::array<double, 3>;

/** @brief Converts a vector to double precision.
 * @param v Source vector.
 * @return Cartesian components. */
inline Point point(const math::Vector &v) { return {v.x, v.y, v.z}; }

/** @brief Computes a scalar product.
 * @param a,b Input vectors.
 * @return Dot product. */
inline double dot(const Point &a, const Point &b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

/** @brief Computes a vector product.
 * @param a,b Input vectors.
 * @return Cross product of a and b. */
inline Point cross(const Point &a, const Point &b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}

/** @brief Normalizes a nonzero vector.
 * @param p Input vector.
 * @return Unit direction. */
inline Point normalized(Point p) {
  const double length = std::sqrt(dot(p, p));
  for (double &component : p)
    component /= length;
  return p;
}

} // namespace reference3d

/// Chamber mirrors in reflection-group sweep order.
inline constexpr std::array MIRROR_SETS = {
    lenses::TETRAHEDRAL_MIRRORS,     lenses::OCTAHEDRAL_MIRRORS,
    lenses::DODECAHEDRAL_MIRRORS,    lenses::TRIANGULAR_PRISM_MIRRORS,
    lenses::SQUARE_PRISM_MIRRORS,    lenses::PENTAGONAL_PRISM_MIRRORS,
    lenses::HEXAGONAL_PRISM_MIRRORS, lenses::OCTAGONAL_PRISM_MIRRORS};

/** @brief Applies a reflection-group matrix.
 * @param matrix Matrix in row-major order.
 * @param p Source vector.
 * @return Transformed vector. */
inline math::Vector apply_matrix(const lenses::ReflectionGroup::Matrix &matrix,
                                 const math::Vector &p) {
  return {matrix[0][0] * p.x + matrix[0][1] * p.y + matrix[0][2] * p.z,
          matrix[1][0] * p.x + matrix[1][1] * p.y + matrix[1][2] * p.z,
          matrix[2][0] * p.x + matrix[2][1] * p.y + matrix[2][2] * p.z};
}

/** @brief Exact sphere exponential.
 * @param p Unit base direction.
 * @param tangent Tangent displacement at p, with length in radians.
 * @return Unit direction reached by the displacement. */
inline math::Vector sphere_exp_reference(math::Vector p, math::Vector tangent) {
  const float length = tangent.length();
  return length > 1e-8f ? p * cosf(length) + tangent * (sinf(length) / length)
                        : p;
}

/** @brief Double-precision reference of a Mobius map on the sphere.
 * @param v Input direction.
 * @param map Nondegenerate coefficients.
 * @return The image of @p v under the stereographic map. */
inline math::Vector reference_mobius(const math::Vector &v,
                                     const math::MobiusParams &map) {
  using C = std::complex<double>;
  const C a(map.a.re, map.a.im), b(map.b.re, map.b.im);
  const C c(map.c.re, map.c.im), d(map.d.re, map.d.im);
  // (n : m) = map * (p : s), p = x + iz over s = |v| - y, which keeps its
  // relative precision near the projection pole.
  const double x = v.x, y = v.y, z = v.z;
  const double r = std::sqrt(x * x + y * y + z * z);
  const bool pole = x == 0.0 && z == 0.0 && y > 0.0;
  const C p = pole ? C(1.0) : C(x, z);
  const double s = pole ? 0.0 : y > 0.0 ? (x * x + z * z) / (r + y) : r - y;
  const C n = a * p + b * s, m = c * p + d * s;
  const double n2 = std::norm(n), m2 = std::norm(m), den = n2 + m2;
  const C cross = n * std::conj(m);
  return math::Vector(static_cast<float>(2.0 * cross.real() / den),
                      static_cast<float>((n2 - m2) / den),
                      static_cast<float>(2.0 * cross.imag() / den));
}

/** @brief Closed-form twist angle at a signed height.
 * @param total Total twist angle.
 * @param distribution Twist concentration.
 * @param height Signed unit-sphere height.
 * @return Twist angle in radians. */
inline double twist_reference_angle(double total, double distribution,
                                    double height) {
  const double a = distribution * lenses::TWIST_PROFILE_MAX;
  return 0.5 * total *
         (a == 0.0 ? height : std::atanh(a * height) / std::atanh(a));
}

/** @brief Compares floating-point representations exactly.
 * @param a First operand.
 * @param b Second operand.
 * @return True for identical representations. */
inline bool float_identical(float a, float b) {
  return std::memcmp(&a, &b, sizeof(float)) == 0;
}

/** @brief Compares vector components by their floating-point representations.
 * @param a First vector.
 * @param b Second vector.
 * @return True for identical component representations. */
inline bool vec_identical(const math::Vector &a, const math::Vector &b) {
  return float_identical(a.x, b.x) && float_identical(a.y, b.y) &&
         float_identical(a.z, b.z);
}

/** @brief Snorm3 half-step quantization plus float encode/decode rounding. */
inline constexpr float SNORM3_COMPONENT_BOUND =
    0.5f / math::Snorm3::SCALE + 1e-7f;

/**
 * @brief Tests whether two vectors agree componentwise within a tolerance.
 * @param a First vector operand.
 * @param b Second vector operand.
 * @param tol Per-component absolute tolerance.
 * @return True if every component of a and b agrees within tol.
 */
inline bool approx_vec(const math::Vector &a, const math::Vector &b,
                       float tol) {
  return approx(a.x, b.x, tol) && approx(a.y, b.y, tol) &&
         approx(a.z, b.z, tol);
}

/** @brief Manhattan distance between two vectors.
 * @param a First point.
 * @param b Second point.
 * @return Sum of absolute coordinate differences. */
inline float manhattan_delta(const math::Vector &a, const math::Vector &b) {
  return std::abs(a.x - b.x) + std::abs(a.y - b.y) + std::abs(a.z - b.z);
}

/** @brief Largest absolute component difference between two vectors.
 * @param a First vector.
 * @param b Second vector.
 * @return Maximum absolute component difference. */
inline float max_component_delta(const math::Vector &a, const math::Vector &b) {
  return hs_test::fold_worst(
      std::abs(a.x - b.x),
      hs_test::fold_worst(std::abs(a.y - b.y), std::abs(a.z - b.z)));
}

/** @brief Central-difference gradient of a scalar field.
 * @param field Callable `float(const math::Vector &)`.
 * @param p Point to differentiate at.
 * @param step Offset along each axis on both sides of @p p.
 * @return Gradient, not normalized. */
inline math::Vector central_difference(const auto &field, const math::Vector &p,
                                       float step) {
  const auto derivative = [&](const math::Vector &axis) {
    return (field(p + axis * step) - field(p - axis * step)) / (2.0f * step);
  };
  return {derivative(math::X_AXIS), derivative(math::Y_AXIS),
          derivative(math::Z_AXIS)};
}

/**
 * @brief Angle between non-zero vectors using double-precision endpoint chords.
 * @param a First vector (non-zero).
 * @param b Second vector (non-zero).
 * @return The angle in radians.
 * @details Double arithmetic preserves small-angle precision; asin loses conditioning approaching pi.
 */
inline double chord_angle_between(const math::Vector &a,
                                  const math::Vector &b) {
  const double ax = a.x, ay = a.y, az = a.z;
  const double bx = b.x, by = b.y, bz = b.z;
  const double na = std::sqrt(ax * ax + ay * ay + az * az);
  const double nb = std::sqrt(bx * bx + by * by + bz * bz);
  const double dx = ax / na - bx / nb;
  const double dy = ay / na - by / nb;
  const double dz = az / na - bz / nb;
  const double chord = std::sqrt(dx * dx + dy * dy + dz * dz);
  return 2.0 * std::asin(std::min(1.0, chord / 2.0));
}

/** @brief Returns angular distance from a unit direction to a geodesic arc.
 * @param p Query direction.
 * @param a First unit arc endpoint.
 * @param b Second unit arc endpoint.
 * @return Angular distance in radians. */
inline float arc_angular_distance(const math::Vector &p, const math::Vector &a,
                                  const math::Vector &b) {
  const auto angle = [](const math::Vector &u, const math::Vector &v) {
    return acosf(hs::clamp(math::dot(u, v), -1.0f, 1.0f));
  };
  const float endpoint_distance = std::min(angle(p, a), angle(p, b));
  math::Vector normal = math::cross(a, b);
  const float normal_length = normal.length();
  if (normal_length < 1e-6f)
    return endpoint_distance;
  normal = normal / normal_length;
  const float offset = math::dot(p, normal);
  math::Vector foot = p - normal * offset;
  const float foot_length = foot.length();
  if (foot_length > 1e-6f) {
    foot = foot / foot_length;
    const float span = angle(a, b);
    if (angle(a, foot) + angle(foot, b) <= span + 1e-4f)
      return asinf(hs::clamp(std::fabs(offset), 0.0f, 1.0f));
  }
  return endpoint_distance;
}
/**
 * @brief Tests whether two quaternions agree within a tolerance.
 * @param a First quaternion operand.
 * @param b Second quaternion operand.
 * @param tol Per-component absolute tolerance.
 * @return True if the scalar and vector parts of a and b agree within tol.
 */
inline bool approx_quat(const math::Quaternion &a, const math::Quaternion &b,
                        float tol) {
  return approx(a.r, b.r, tol) && approx_vec(a.v, b.v, tol);
}
/**
 * @brief Tests whether two complex numbers agree within a tolerance.
 * @param a First complex operand.
 * @param b Second complex operand.
 * @param tol Per-component absolute tolerance.
 * @return True if the real and imaginary parts of a and b agree within tol.
 */
inline bool approx_complex(const math::Complex &a, const math::Complex &b,
                           float tol) {
  return approx(a.re, b.re, tol) && approx(a.im, b.im, tol);
}

/** @brief Point of a supplied-basis ring at a progress, in double precision.
 * @param b Ring frame; v is the axis.
 * @param radius Angular radius in hemisphere units.
 * @param origin Azimuth of progress 0 from u toward w, radians.
 * @param progress Progress in turns.
 * @return v cos θ + (u cos a + w sin a) sin θ, θ = radius·π/2,
 *         a = origin + 2π·progress. */
inline math::Vector ring_reference_point(const math::Basis &b, double radius,
                                         double origin, double progress) {
  const double theta = radius * (std::acos(-1.0) / 2.0);
  const double a = origin + 2.0 * std::acos(-1.0) * progress;
  const double ct = std::cos(theta), st = std::sin(theta);
  const double ca = std::cos(a), sa = std::sin(a);
  const auto axis = [&](float v, float u, float w) {
    return float(double(v) * ct + (double(u) * ca + double(w) * sa) * st);
  };
  return math::Vector(axis(b.v.x, b.u.x, b.w.x), axis(b.v.y, b.u.y, b.w.y),
                      axis(b.v.z, b.u.z, b.w.z));
}

/** @brief Progress of a direction about a supplied-basis ring.
 * @param b Ring frame; v is the axis.
 * @param origin Azimuth of progress 0 from u toward w, radians.
 * @param p Direction off the axis.
 * @return wrap01((atan2(p·w, p·u) − origin) / 2π). */
inline double ring_reference_progress(const math::Basis &b, double origin,
                                      const math::Vector &p) {
  const auto dot = [&](const math::Vector &a) {
    return double(a.x) * p.x + double(a.y) * p.y + double(a.z) * p.z;
  };
  const double turn =
      (std::atan2(dot(b.w), dot(b.u)) - origin) / (2.0 * std::acos(-1.0));
  return turn - std::floor(turn);
}

/** @brief Shortest signed gap between two progresses.
 * @param a,b Progress in turns.
 * @return a − b wrapped to [−0.5, 0.5] turns. */
inline double progress_gap(double a, double b) {
  return std::remainder(a - b, 1.0);
}

} // namespace hs_test

/** @brief Compares operands once with a tolerant predicate.
 * @param pred Comparison predicate name.
 * @param a First operand.
 * @param b Second operand.
 * @param tol Comparison tolerance. */
#define HS_EXPECT_APPROX(pred, a, b, tol)                                      \
  do {                                                                         \
    const auto hs_lhs = (a);                                                   \
    const auto hs_rhs = (b);                                                   \
    hs_test::report_cmp(hs_test::pred(hs_lhs, hs_rhs, (tol)), hs_lhs, hs_rhs,  \
                        #a " ~= " #b " (tol=" #tol ")", __func__, __FILE__,    \
                        __LINE__);                                             \
  } while (0)

/**
 * @brief Asserts vector equality and prints both operands componentwise on failure.
 * @param a First vector.
 * @param b Second vector.
 * @param tol Per-component tolerance.
 */
#define HS_EXPECT_VEC(a, b, tol) HS_EXPECT_APPROX(approx_vec, a, b, tol)
/** @brief Asserts quaternion equality within a tolerance.
 * @param a First quaternion.
 * @param b Second quaternion.
 * @param tol Per-component tolerance. */
#define HS_EXPECT_QUAT(a, b, tol) HS_EXPECT_APPROX(approx_quat, a, b, tol)
/** @brief Asserts complex equality within a tolerance.
 * @param a First complex value.
 * @param b Second complex value.
 * @param tol Per-component tolerance. */
#define HS_EXPECT_COMPLEX(a, b, tol) HS_EXPECT_APPROX(approx_complex, a, b, tol)
