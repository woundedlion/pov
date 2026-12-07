/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <cmath>
#include "core/math/spherical.h"
#include "core/platform/platform.h"

/** @file ring.h
 * @brief The ring definition shared by Plot emission, Scan strokes and SDF
 *        distance.
 */

namespace Render {

/**
 * @brief A circle on the unit sphere with an origin for its progress.
 * @details With θ = radius·π/2, progress s in [0, 1) names the point
 * p = v cos θ + (u cos a + w sin a) sin θ at a = phase_origin + 2πs, and a
 * point p carries progress wrap01((atan2(p·w, p·u) − phase_origin) / 2π).
 * The basis applies as supplied at every radius. Radii 0 and 2 collapse the
 * ring to v and −v, where progress is unspecified.
 */
struct Ring {
  math::Basis basis;  ///< Orthonormal frame; v is the ring axis.
  float radius;       ///< Angular radius in hemisphere units, in [0, 2].
  float phase_origin; ///< Azimuth of progress 0, from u toward w (radians).

  /**
   * @brief Builds a ring.
   * @param frame Orthonormal frame; v is the ring axis.
   * @param angular_radius Angular radius in hemisphere units, in [0, 2].
   * @param origin Azimuth of progress 0, from u toward w (radians).
   */
  Ring(const math::Basis &frame, float angular_radius, float origin = 0.0f)
      : basis(frame), radius(angular_radius), phase_origin(origin) {
    HS_CHECK(radius >= 0.0f && radius <= 2.0f, "Ring: radius outside [0, 2]");
  }

  /** @brief Colatitude of the ring about v.
   *  @return radius·π/2, in radians. */
  float polar() const { return radius * (math::PI_F / 2.0f); }

  /** @brief Frame turned about v so that u points at progress 0.
   *  @return The basis rotated by phase_origin in its u-w plane. */
  math::Basis progress_basis() const {
    const float c = cosf(phase_origin);
    const float s = sinf(phase_origin);
    return {basis.u * c + basis.w * s, basis.v, basis.w * c - basis.u * s};
  }
};

} // namespace Render
