/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <cmath>
#include "core/engine/concepts.h"
#include "core/math/spherical.h"
#include "core/platform/platform.h"
#include "core/render/render_policy.h"
#include "core/render/ring.h"

/** @file shapes.h
 * @brief The polygon, star, flower and distorted-ring definitions shared by
 *        Plot emission, Scan strokes and SDF distance.
 */

namespace Render {

/**
 * @brief Frame, radius, corner count and phase origin of a regular shape.
 * @details Corners lie in the corner frame: the supplied basis at radius r up
 * to 1, and past 1 the antipodal basis (−u, −v, w) at radius 2 − r. Corner
 * azimuths run from the corner frame's u toward its w, measured from
 * phase_origin, and corner progress increases with azimuth.
 */
struct RegularShape {
  math::Basis basis;  ///< Orthonormal frame; v is the shape axis.
  float radius;       ///< Angular radius in hemisphere units, in [0, 2].
  int sides;          ///< Positive side, point or petal count.
  float phase_origin; ///< Corner-frame azimuth the corners are measured from.

  /**
   * @brief Builds a regular shape.
   * @param frame Orthonormal frame; v is the shape axis.
   * @param angular_radius Angular radius in hemisphere units, in [0, 2].
   * @param count Positive side, point or petal count.
   * @param origin Corner-frame azimuth the corners are measured from (radians).
   */
  RegularShape(const math::Basis &frame, float angular_radius, int count,
               float origin = 0.0f)
      : basis(frame), radius(angular_radius), sides(count),
        phase_origin(origin) {
    HS_CHECK(radius >= 0.0f && radius <= 2.0f,
             "RegularShape: radius outside [0, 2]");
    HS_CHECK(sides >= 1, "RegularShape: sides %d < 1", sides);
  }

  /** @brief Whether the corners lie in the antipodal frame.
   *  @return True past radius 1. */
  bool folded() const { return radius > 1.0f; }

  /** @brief Frame the corners lie in.
   *  @return The supplied basis, or (−u, −v, w) past radius 1. */
  math::Basis corner_basis() const {
    return math::get_antipode(basis, radius).first;
  }

  /** @brief Corner radius of a shape of a given radius.
   *  @param r Angular radius in hemisphere units, in [0, 2].
   *  @return r, or 2 − r past radius 1, in hemisphere units. */
  static float corner_radius_of(float r) { return r > 1.0f ? 2.0f - r : r; }

  /** @brief Corner radius about the corner frame's axis.
   *  @return r, or 2 − r past radius 1, in hemisphere units. */
  float corner_radius() const { return corner_radius_of(radius); }

  /** @brief Colatitude of the outer corners about the corner frame's axis.
   *  @return corner_radius()·π/2, in radians. */
  float corner_polar() const { return corner_radius() * (math::PI_F / 2.0f); }
};

/**
 * @brief A regular polygon.
 * @details Corner k sits at corner-frame azimuth phase_origin + (2k + 1)π/sides
 * and colatitude corner_polar() and carries progress k/sides, so phase_origin
 * names the midpoint azimuth of the edge that closes onto corner 0. Edges join
 * consecutive corners.
 */
struct Polygon : RegularShape {
  using RegularShape::RegularShape;

  /** @brief Adopts a shared shape description.
   *  @param shape Frame, radius, side count and phase origin. */
  explicit Polygon(const RegularShape &shape) : RegularShape(shape) {}

  /** @brief Ring through the corners in the corner frame.
   *  @return Ring whose progress k/sides is corner k. */
  Ring corner_ring() const {
    return Ring(corner_basis(), corner_radius(),
                phase_origin + math::PI_F / sides);
  }
};

/**
 * @brief A regular star.
 * @details Corner i of 2·sides sits at corner-frame azimuth
 * phase_origin + iπ/sides and carries progress i/(2·sides). Even corners are
 * tips at colatitude corner_polar(); odd corners are inner corners at
 * corner_polar()·STAR_INNER_RATIO. The continuous Plot levels instead use the
 * supplied basis at every radius, with tips at colatitude radius·π/2. Their
 * inner colatitude increases linearly from STAR_INNER_RATIO·π/2 at radius 1
 * to π at radius 2.
 */
struct Star : RegularShape {
  using RegularShape::RegularShape;

  /** @brief Adopts a shared shape description.
   *  @param shape Frame, radius, point count and phase origin. */
  explicit Star(const RegularShape &shape) : RegularShape(shape) {}

  /** @brief Colatitude of the inner corners about the corner frame's axis.
   *  @return corner_polar()·STAR_INNER_RATIO, in radians. */
  float inner_polar() const { return corner_polar() * STAR_INNER_RATIO; }
};

/**
 * @brief A flower centred on the corner frame's antipode −corner_basis().v.
 * @details Vertex i of 2·sides sits at corner-frame azimuth
 * phase_origin + iπ/sides, at angular distance corner_polar() from the centre,
 * and carries progress i/(2·sides). Plot edges are straight in the
 * azimuthal-equidistant chart about corner_basis().v, so edge i bows away from
 * the centre into a petal about azimuth phase_origin + (i + ½)π/sides. The
 * filled flower has `sides` petals whose tips sit at azimuth
 * phase_origin + 2πk/sides, corner_polar() from the centre.
 */
struct Flower : RegularShape {
  using RegularShape::RegularShape;

  /** @brief Adopts a shared shape description.
   *  @param shape Frame, radius, petal count and phase origin. */
  explicit Flower(const RegularShape &shape) : RegularShape(shape) {}
};

/**
 * @brief A ring whose colatitude is offset by a function of its progress.
 * @details Progress s follows the centerline's rule: azimuth
 * a = phase_origin + 2πs in the supplied basis at every radius. The point at
 * progress s lies at colatitude centerline.polar() + shift(s) about
 * centerline.basis.v, so a positive shift moves it away from the axis.
 */
struct DistortedRing {
  Ring centerline; ///< Undisplaced centerline and its progress rule.
  ScalarFn shift;  ///< Colatitude offset at progress s in [0, 1), radians.

  /**
   * @brief Builds a distorted ring.
   * @param undisplaced Undisplaced centerline and its progress rule.
   * @param offset Colatitude offset at progress s in [0, 1), radians.
   */
  DistortedRing(const Ring &undisplaced, ScalarFn offset)
      : centerline(undisplaced), shift(offset) {}

  /** @brief Point at a progress.
   *  @param s Progress in [0, 1).
   *  @return Unit direction at azimuth phase_origin + 2πs and colatitude
   *          centerline.polar() + shift(s). */
  math::Vector point(float s) const {
    const math::Basis &b = centerline.basis;
    const float polar = centerline.polar() + shift(s);
    const float a = centerline.phase_origin + 2.0f * math::PI_F * s;
    const math::Vector tangent = b.u * cosf(a) + b.w * sinf(a);
    return (b.v * cosf(polar) + tangent * sinf(polar)).normalized();
  }
};

} // namespace Render
