/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file chemotaxis.h
 * @brief Three-sensor steering on a spherical scalar field.
 */

#include "core/math/fast_math.h"
#include "core/math/rotation_math.h"
#include "core/platform/platform.h"
#include <algorithm>
#include <cmath>

namespace Animation {

/** @brief A forward sensor and two flanking sensors on a common tangent-plane line. */
class Chemotaxis {
public:
  /** @brief Sensor and steering angles in radians, concentration in field units. */
  struct Params {
    float distance; ///< Arc to the center sensor, in [0, π/2).
    float angle; ///< Bearing of each side sensor from the heading, in [0, π/2).
    float turn;  ///< Deflection toward the stronger flank.
    float escape;   ///< Random turn limit when both flanks beat the center.
    float jitter;   ///< Random deflection at or below the crowding threshold.
    float crowding; ///< Center concentration above which exploration changes.
    float crowded_jitter; ///< Random deflection above crowding.
  };

  /** @brief Prepares sensor offsets shared by all agents.
   * @param params Nonnegative angles. Maximum turn plus jitter must not exceed π.
   */
  explicit Chemotaxis(Params params) : params(params) {
    HS_CHECK(params.distance >= 0 && params.distance < math::PI_F * .5f &&
                 params.angle >= 0 && params.angle < math::PI_F * .5f &&
                 params.turn >= 0 && params.escape >= 0 && params.jitter >= 0 &&
                 params.crowded_jitter >= 0 &&
                 std::max(params.turn, params.escape) +
                         std::max(params.jitter, params.crowded_jitter) <=
                     math::PI_F &&
                 hs::finite(params.crowding),
             "Chemotaxis: invalid steering parameters");
    radial = cosf(params.distance);
    forward = sinf(params.distance);
    const float offset = forward * tanf(params.angle);
    flank_scale = 1.0f / sqrtf(1.0f + offset * offset);
    lateral = offset * flank_scale;
  }

  /** @brief Turns toward a concentration peak or explores out of a trough.
   * @tparam Sample Scalar field sampler.
   * @tparam Random Signed noise source.
   * @param position Unit surface normal.
   * @param velocity Tangent with squared speed at least math::EPS_NORMALIZE_SQ.
   * @param sample Callable returning concentration at a unit direction.
   * @param random_signed Callable drawing in [-1, 1], once for escape when in
   * a trough, then once for jitter.
   * @return Unit tangent heading independent of incoming speed.
   */
  template <typename Sample, typename Random>
  HS_HOT_INLINE math::Vector
  heading(const math::Vector &position, const math::Vector &velocity,
          Sample &&sample, Random &&random_signed) const {
    const auto side = math::cross(position, velocity).normalized();
    const auto ahead = math::cross(side, position);
    const auto center = position * radial + ahead * forward;
    const auto base = center * flank_scale;
    const auto offset = side * lateral;
    const float middle = sample(center);
    const float left = sample(base + offset);
    const float right = sample(base - offset);
    float yaw = 0;
    if (middle < std::min(left, right))
      yaw = random_signed() * params.escape;
    else if (middle < std::max(left, right))
      yaw = left > right ? params.turn : -params.turn;
    yaw += random_signed() *
           (middle > params.crowding ? params.crowded_jitter : params.jitter);

    if (yaw == 0)
      return ahead;
    float sine, cosine;
    math::poly_sincosf_0_pi(fabsf(yaw), sine, cosine);
    return ahead * cosine + side * copysignf(sine, yaw);
  }

private:
  Params params;
  float radial, forward, flank_scale, lateral;
};

} // namespace Animation
