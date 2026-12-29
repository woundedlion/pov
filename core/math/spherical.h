/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file spherical.h
 * @brief Spherical generators, bases, transport, arcs, and sector helpers.
 */

#include "core/math/3dmath.h"
#include <algorithm>
#include <utility>

namespace math {
/**
 * @brief Unit vector along the Cartesian X-axis.
 */
inline constexpr Vector X_AXIS{1, 0, 0};
/**
 * @brief Unit vector along the Cartesian Y-axis.
 */
inline constexpr Vector Y_AXIS{0, 1, 0};
/**
 * @brief Unit vector along the Cartesian Z-axis.
 */
inline constexpr Vector Z_AXIS{0, 0, 1};
/**
 * @brief Unit vector along the Cartesian Y-axis.
 */
inline constexpr Vector UP = Y_AXIS;

/** @brief The unit vectors v with dot(v, axis) >= cosine. */
struct SphericalCap {
  Vector axis;  ///< Unit axis.
  float cosine; ///< Cosine of the angular radius; at most -1 for the sphere.
};

/**
 * @brief Calculates a point on the Fibonacci spiral on the unit sphere.
 * @param n The total number of points in the spiral (must be positive).
 * @param eps Latitude offset in index units. A value of 0.5 centers each point
 *            in its equal-area band.
 * @param i The index of the point to calculate.
 * @return The point on the unit sphere.
 */
HS_FLASH_MEMBER inline Vector fib_spiral(int n, float eps, int i) {
  HS_CHECK(n > 0, "fib_spiral: n must be positive");
  // Clamp keeps |y| <= 1, so the ring radius never takes sqrtf of a negative.
  float y = hs::clamp(1.0f - (2.0f * (static_cast<float>(i) + eps)) /
                                 static_cast<float>(n),
                      -1.0f, 1.0f);
  float radius = sqrtf(1.0f - y * y);
  constexpr double INV_PHI_PRECISE = 0.6180339887498948482;
  const float theta = static_cast<float>(
      std::fmod(2.0 * PI * static_cast<double>(i) * INV_PHI_PRECISE, 2.0 * PI));
  // Y-up.
  return Vector(radius * cosf(theta), y, radius * sinf(theta));
}

/**
 * @brief Generates a uniformly distributed 3D unit vector (direction) from the
 * supplied RNG using Marsaglia's method.
 * @param random Generator supplying the random draws.
 * @return A normalized random Vector.
 */
inline Vector random_vector(hs::Pcg32 &random) {
  float v1, v2, s;
  do {
    v1 = 2.0f * hs::random_to_unit(random()) - 1.0f;
    v2 = 2.0f * hs::random_to_unit(random()) - 1.0f;
    s = v1 * v1 + v2 * v2;
  } while (s >= 1.0f || s == 0.0f);

  float sqrt_one_minus_s = sqrtf(1.0f - s);
  return Vector(2.0f * v1 * sqrt_one_minus_s, 2.0f * v2 * sqrt_one_minus_s,
                1.0f - 2.0f * s);
}

/** @brief Generates a uniform unit direction from the global RNG.
 * @return A normalized random vector. */
inline Vector random_vector() { return random_vector(hs::random()); }

/**
 * @brief Parameters defining a Lissajous curve.
 */
struct LissajousParams {
  float m1;     /**< Azimuthal rate about Y in radians per unit t. */
  float m2;     /**< Polar-angle rate in radians per unit t. */
  float a;      /**< Azimuthal phase shift in radians. */
  float domain; /**< The total duration (t) over which the curve is drawn. */
};

/**
 * @brief Calculates a 3D point on the unit sphere corresponding to a spherical
 * Lissajous curve.
 * @param m1 Azimuthal rate about Y in radians per unit t.
 * @param m2 Polar-angle rate in radians per unit t.
 * @param a Azimuthal phase shift in radians.
 * @param t Time variable (or position along the domain).
 * @return The calculated 3D point (unit vector).
 */
inline Vector lissajous(float m1, float m2, float a, float t) {
  return Vector(sinf(m2 * t) * cosf(m1 * t - a), cosf(m2 * t),
                sinf(m2 * t) * sinf(m1 * t - a));
}

/**
 * @brief An orthonormal basis { u, v, w } whose *middle* axis is the normal:
 * `v` is the normal, and `u`, `w` span the plane perpendicular to it.
 */
struct Basis {
  /// First in-plane axis.
  Vector u;
  Vector v; ///< Normal axis.
  Vector w; ///< Second in-plane axis.
};

/**
 * @brief Rotates a basis by a unit quaternion; the axes stay orthonormal.
 * @param b Basis to rotate.
 * @param q Unit rotation quaternion.
 * @return The basis with every axis rotated by @p q.
 */
inline Basis rotate(const Basis &b, const Quaternion &q) {
  return {rotate(b.u, q), rotate(b.v, q), rotate(b.w, q)};
}

/**
 * @brief Creates a basis { u, v, w } from an orientation and normal.
 * @param orientation The orientation quaternion; MUST be unit length
 *   (HS_CHECK-trapped).
 * @param normal The normal vector; after rotation it becomes the 'v' axis. MUST
 *   be non-zero; a zero (or rotation-collapsed) normal traps.
 * @return The constructed Basis.
 */
inline Basis make_basis(const Quaternion &orientation, const Vector &normal) {
  const float orientation_norm_sq = orientation.squared_magnitude();
  HS_CHECK(std::abs(orientation_norm_sq - 1.0f) < EPS_UNIT_QUAT_SQ,
           "make_basis: orientation |q|^2 is %d/1000, not unit",
           orientation_norm_sq < 1.0e6f
               ? static_cast<int>(orientation_norm_sq * 1000.0f)
               : static_cast<int>(INT32_MIN));
  Vector v = rotate(normal, orientation).normalized();
  Vector ref = rotate(least_parallel_axis(normal), orientation);
  Vector u = cross(v, ref).normalized();
  Vector w = cross(v, u);
  return {u, v, w};
}

/**
 * @brief First tangent-basis vector at a unit vertex.
 * @details The frame's second vector is cross(normal, u).
 * @param normal Unit vertex normal.
 * @param pole_reference_cos Maximum |normal.y| for the +Y reference, otherwise +X.
 * @return A unit tangent at @p normal.
 */
HS_O3_FN inline Vector tangent_axis(const Vector &normal,
                                    float pole_reference_cos = 0.99f) {
  const Vector axis =
      std::abs(normal.y) > pole_reference_cos ? Vector(X_AXIS) : Vector(Y_AXIS);
  return cross(normal, axis).normalized();
}

/** Conditioning bound on |cross(from, to)|^2 for parallel_transport; below it
 *  the great circle is ill-determined. */
inline constexpr float MIN_TRANSPORT_CROSS_SQ = 1e-4f;

/**
 * @brief Parallel-transports a tangent along the great-circle arc between two
 *        unit vectors.
 * @param from Unit vector the tangent is attached to.
 * @param to Unit vector the tangent is carried to.
 * @param tangent Tangent at @p from.
 * @return The tangent at @p to.
 * @details Traps near antipodal endpoints when dot(from, to) is nonpositive
 *   and |cross(from, to)|^2 is at most MIN_TRANSPORT_CROSS_SQ.
 */
inline Vector parallel_transport(const Vector &from, const Vector &to,
                                 const Vector &tangent) {
  const float denominator = 1.0f + dot(from, to);
  HS_CHECK(denominator > 1.0f ||
               dot(cross(from, to), cross(from, to)) > MIN_TRANSPORT_CROSS_SQ,
           "parallel_transport: antipodal endpoints");
  return tangent - (from + to) * (dot(tangent, to) / denominator);
}

/**
 * @brief Adjusted basis and radius for drawing on the opposite side of the
 * sphere.
 * @param basis The current basis {u, v, w}.
 * @param radius Angular radius in hemisphere units, in [0, 2]. A radius of 1
 *               gives a great circle.
 * @return The adjusted basis and radius in hemisphere units.
 */
inline std::pair<Basis, float> get_antipode(const Basis &basis, float radius) {
  if (radius > 1.0f) {
    Basis new_basis;
    new_basis.u = -basis.u; // Flip U to maintain chirality
    new_basis.v = -basis.v; // Flip V (Antipode)
    new_basis.w = basis.w;  // W stays (Rotation axis)
    return {new_basis, 2.0f - radius};
  }
  return {basis, radius};
}

/** @brief Inward unit cap tangents bounding a spherical great-circle arc. */
struct SphericalArcCaps {
  Vector start; ///< Inward unit tangent at arc start (`cross(normal, a)`).
  Vector end;   ///< Inward unit tangent at arc end (`cross(b, normal)`).
};

/** @brief Orthonormal frame for a spherical great-circle arc. */
struct SphericalArc {
  Vector normal;         ///< Unit normal to the great-circle plane.
  SphericalArcCaps caps; ///< Inward endpoint cap tangents.
};

/**
 * @brief Builds an orthonormal great-circle arc frame from two unit endpoints.
 * @details Antipodes select the semicircle through the start tangent.
 * @param a Unit start direction.
 * @param b Unit end direction.
 * @return Great-circle normal and inward endpoint cap tangents.
 */
HS_FLASH_MEMBER inline SphericalArc make_spherical_arc(const Vector &a,
                                                       const Vector &b) {
  const Vector cr = cross(a, b);
  const float n2 = dot(cr, cr);
  if (n2 > EPS_NORMALIZE_SQ) {
    const Vector normal = cr * (1.0f / sqrtf(n2));
    return {normal, {cross(normal, a), cross(b, normal)}};
  }
  const Vector normal = perpendicular_axis(a);
  const Vector start = cross(normal, a);
  return {normal, {start, dot(a, b) < 0.0f ? start : -start}};
}

/**
 * @brief Squared cap penalty from inward tangent projections.
 * @param ta Start projection.
 * @param tb End projection.
 * @return Squared negative projection beyond the arc span, or zero inside.
 */
HS_HOT_INLINE inline float spherical_arc_cap_sin_sq(float ta, float tb) {
  const float penalty = std::min(0.0f, std::min(ta, tb));
  return penalty * penalty;
}

/**
 * @brief Squared sine of the endpoint-cap penalty for a spherical arc.
 * @param q Unit query direction.
 * @param caps Inward endpoint cap tangents of the arc.
 * @return Squared sine of the distance past the nearest violated endpoint cap,
 *         or 0 inside the arc span.
 */
HS_HOT_INLINE inline float
spherical_arc_cap_sin_sq(const Vector &q, const SphericalArcCaps &caps) {
  return spherical_arc_cap_sin_sq(dot(q, caps.start), dot(q, caps.end));
}

/**
 * @brief Signed angle to the projection of a ray on a great circle.
 * @param q Query direction.
 * @param normal Unit normal of the oriented great circle.
 * @param tangent Unit forward tangent at the start.
 * @param along Previously computed dot(q, tangent).
 * @return Radians from the start, before endpoint clipping.
 */
HS_HOT_INLINE inline float spherical_arc_offset(const Vector &q,
                                                const Vector &normal,
                                                const Vector &tangent,
                                                float along) {
  // The two in-plane components share a scale, which cancels in atan2.
  return precise_atan2(along, dot(q, cross(tangent, normal)));
}

/** @brief Clamped chord parameter from inward tangent projections.
 * @param ta Start projection.
 * @param tb End projection.
 * @return Fraction along the chord, clipped to the nearest endpoint. */
HS_HOT_INLINE inline float spherical_arc_chord_param(float ta, float tb) {
  if (std::min(ta, tb) <= 0.0f)
    return ta <= tb ? 0.0f : 1.0f;
  const float sum = ta + tb;
  return sum > 1.0e-7f ? ta / sum : 0.0f;
}

/**
 * @brief Normalized chord parameter along a spherical arc in [0, 1].
 * @details Antipodal caps give 0.5 inside the semicircle and 0 when the
 *          tangent sum is at most 1e-7, including at both endpoints.
 * @param q Unit query direction.
 * @param caps Inward endpoint cap tangents of the arc.
 * @return Clamped parameter in [0, 1] from start (0) to end (1).
 */
HS_HOT_INLINE inline float spherical_arc_param(const Vector &q,
                                               const SphericalArcCaps &caps) {
  return spherical_arc_chord_param(dot(q, caps.start), dot(q, caps.end));
}

/**
 * @brief Squared sine of geodesic distance from unit vector @p q to @p arc.
 * @param q Unit query direction.
 * @param arc Great-circle arc frame.
 * @param[out] h Clamped chord parameter as in spherical_arc_param().
 * @return Squared sine of the geodesic distance.
 */
HS_HOT_INLINE inline float
spherical_arc_sin_dist_sq(const Vector &q, const SphericalArc &arc, float &h) {
  const float dn = dot(q, arc.normal);
  const float d2 = dn * dn;
  const float ta = dot(q, arc.caps.start);
  const float tb = dot(q, arc.caps.end);
  h = spherical_arc_chord_param(ta, tb);
  return d2 + spherical_arc_cap_sin_sq(ta, tb);
}

/**
 * @brief Lifts a 2D point on a plane at height @p height onto the unit sphere.
 * @param x Plane tangent x-coordinate.
 * @param y Plane tangent y-coordinate.
 * @param height Outward normal distance of the tangent plane.
 * @return Unit vector `(x, y, height) / |(x, y, height)|`.
 */
HS_HOT_INLINE inline Vector gnomonic_lift(float x, float y, float height) {
  const float len_sq = x * x + y * y + height * height;
  HS_AUDIT_CHECK(len_sq >= EPS_NORMALIZE_SQ);
  const float inv = 1.0f / sqrtf(len_sq);
  return Vector(x * inv, y * inv, height * inv);
}

/**
 * @brief Chord-based geodesic angle in [0, pi] between two unit vectors.
 * @param a First unit vector.
 * @param b Second unit vector.
 * @return Geodesic angle in radians without dot-product cancellation at small
 *         angles.
 */
HS_FLASH_INLINE inline float geodesic_angle(const Vector &a, const Vector &b) {
  return 2.0f * asinf(hs::clamp(0.5f * (b - a).length(), 0.0f, 1.0f));
}

/**
 * @brief Sine of spherical distance to a small circle of angular radius.
 * @param sin_theta Sine of query colatitude relative to the circle center.
 * @param cos_theta Cosine of query colatitude relative to the circle center.
 * @param sin_radius Sine of the small circle's angular radius.
 * @param cos_radius Cosine of the small circle's angular radius.
 * @return `|sin(theta - radius)|`, zero on the circle.
 */
HS_HOT_INLINE inline float small_circle_sin_dist(float sin_theta,
                                                 float cos_theta,
                                                 float sin_radius,
                                                 float cos_radius) {
  return fabsf(sin_theta * cos_radius - cos_theta * sin_radius);
}

/**
 * @brief Sine of spherical distance to a small circle given planar radius.
 * @param sin_theta Sine of query colatitude relative to the circle center.
 * @param cos_theta Cosine of query colatitude relative to the circle center.
 * @param radius Planar radius of the circle on a plane at @p height.
 * @param height Plane height along the circle axis.
 * @return `|sin(theta - atan2(radius, height))|`.
 */
HS_HOT_INLINE inline float small_circle_sin_dist_planar(float sin_theta,
                                                        float cos_theta,
                                                        float radius,
                                                        float height) {
  const float inv = 1.0f / sqrtf(height * height + radius * radius);
  return small_circle_sin_dist(sin_theta, cos_theta, radius * inv,
                               height * inv);
}

/**
 * @brief Maps a 2D point `(x, y)` to its counter-clockwise sector index.
 * @param x Horizontal coordinate.
 * @param y Vertical coordinate.
 * @param sectors Number of equal angular sectors (at least 1).
 * @return Sector index in `[0, sectors)`.
 * @details A point on a boundary ray may return either adjacent sector, and the
 * origin may return any sector.
 */
HS_HOT_INLINE inline int angular_sector(float x, float y, int sectors) {
  if (sectors == 4) {
    if (y >= 0.0f)
      return x >= 0.0f ? 0 : 1;
    return x < 0.0f ? 2 : 3;
  }
  if (sectors == 3) {
    const float sx = SQRT_3 * x;
    if (y >= 0.0f)
      return (sx + y >= 0.0f) ? 0 : 1;
    return (sx - y >= 0.0f) ? 2 : 1;
  }
  if (sectors == 6) {
    const float sx = SQRT_3 * x;
    if (y >= 0.0f)
      return (y < sx) ? 0 : ((y >= -sx) ? 1 : 2);
    return (y > sx) ? 3 : ((y <= -sx) ? 4 : 5);
  }
  if (sectors == 5) {
    constexpr float T72 = 3.07768354f;
    constexpr float T36 = 0.72654253f;
    if (y >= 0.0f) {
      if (x >= 0.0f)
        return (y <= T72 * x) ? 0 : 1;
      return (y >= -T36 * x) ? 1 : 2;
    }
    if (x >= 0.0f)
      return (y < -T72 * x) ? 3 : 4;
    return (y >= T36 * x) ? 2 : 3;
  }
  if (sectors == 8) {
    const float ax = fabsf(x), ay = fabsf(y);
    // Keep atan2f's rounding on the sector boundaries.
    if (fminf(fminf(ax, ay), fabsf(ax - ay)) > 2.0e-6f * fmaxf(ax, ay)) {
      if (y > 0.0f)
        return x > 0.0f ? (ax > ay ? 0 : 1) : (ax > ay ? 3 : 2);
      return x < 0.0f ? (ax > ay ? 4 : 5) : (ax > ay ? 7 : 6);
    }
  }
  float ang = atan2f(y, x);
  if (ang < 0.0f)
    ang += TWO_PI_F;
  const int m =
      static_cast<int>(ang * (static_cast<float>(sectors) * (1.0f / TWO_PI_F)));
  return m < sectors ? m : sectors - 1;
}

} // namespace math
