/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file chemotaxis.h
 * @brief Three-sensor steering on a spherical scalar field.
 */

#include "core/math/rotation_interpolation.h"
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
    const float OFFSET = forward * tanf(params.angle);
    flank_scale = 1.0f / sqrtf(1.0f + OFFSET * OFFSET);
    lateral = OFFSET * flank_scale;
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
    const auto SIDE = math::cross(position, velocity).normalized();
    const auto AHEAD = math::cross(SIDE, position);
    const auto CENTER = position * radial + AHEAD * forward;
    const auto BASE = CENTER * flank_scale;
    const auto OFFSET = SIDE * lateral;
    const float MIDDLE = sample(CENTER);
    const float LEFT = sample(BASE + OFFSET);
    const float RIGHT = sample(BASE - OFFSET);
    float yaw = 0;
    if (MIDDLE < std::min(LEFT, RIGHT))
      yaw = random_signed() * params.escape;
    else if (MIDDLE < std::max(LEFT, RIGHT))
      yaw = LEFT > RIGHT ? params.turn : -params.turn;
    yaw += random_signed() *
           (MIDDLE > params.crowding ? params.crowded_jitter : params.jitter);

    if (yaw == 0)
      return AHEAD;
    float sine, cosine;
    math::poly_sincosf_0_pi(fabsf(yaw), sine, cosine);
    return AHEAD * cosine + SIDE * copysignf(sine, yaw);
  }

private:
  Params params;
  float radial, forward, flank_scale, lateral;
};

} // namespace Animation
