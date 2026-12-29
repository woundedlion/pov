/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */

#pragma once

/**
 * @file easing.h
 * @brief Easing curves from easings.net; unclamped unless the math needs a
 *        guard.
 */

#include <cmath>
#include "core/math/math_constants.h"

namespace math {

/**
 * @brief Easing function: Cubic Interpolation (In-Out).
 * @param t The time factor (0.0 to 1.0).
 * @return The eased factor.
 */
inline float ease_in_out_cubic(float t) {
  return t < 0.5f ? 4 * t * t * t
                  : 1 - (-2 * t + 2) * (-2 * t + 2) * (-2 * t + 2) / 2;
}

/**
 * @brief Easing function: Sine Interpolation (In-Out).
 * @param t The time factor (0.0 to 1.0).
 * @return The eased factor.
 */
inline float ease_in_out_sin(float t) { return -(cosf(PI_F * t) - 1) / 2; }

/**
 * @brief Easing function: Sine Interpolation (In).
 * @param t The time factor (0.0 to 1.0).
 * @return The eased factor.
 */
inline float ease_in_sin(float t) { return 1 - cosf((t * PI_F) / 2); }

/**
 * @brief Easing function: Sine Interpolation (Out).
 * @param t The time factor (0.0 to 1.0).
 * @return The eased factor.
 */
inline float ease_out_sin(float t) { return sinf((t * PI_F) / 2); }

/**
 * @brief Easing function: Cubic Interpolation (In).
 * @param t The time factor (0.0 to 1.0).
 * @return The eased factor.
 */
inline float ease_in_cubic(float t) { return t * t * t; }

/**
 * @brief Easing function: Circular Interpolation (In).
 * @param t The time factor (0.0 to 1.0).
 * @return The eased factor.
 */
inline float ease_in_circ(float t) {
  // Clamp the radicand: 1 - t*t goes negative for t outside [-1,1] -> sqrt NaN.
  return 1 - sqrtf(fmaxf(0.0f, 1 - t * t));
}

/**
 * @brief Easing function: Linear interpolation (no easing).
 * @param t The time factor (0.0 to 1.0).
 * @return The eased factor.
 */
inline float ease_linear(float t) { return t; }

/**
 * @brief Easing function: Exponential Interpolation (Out).
 * @param t The time factor (0.0 to 1.0).
 * @return The eased factor.
 */
inline float ease_out_expo(float t) {
  // Pin exactly 1 (the formula reaches 1 - 2^-10); floor at 0 (2^(-10t)
  // explodes for t < 0).
  return t <= 0.0f ? 0.0f : t == 1.0f ? 1.0f : 1.0f - exp2f(-10.0f * t);
}

/**
 * @brief Easing function: Circular Interpolation (Out).
 * @param t The time factor (0.0 to 1.0).
 * @return The eased factor.
 */
inline float ease_out_circ(float t) {
  // Clamp the radicand against sqrt NaN.
  return sqrtf(fmaxf(0.0f, 1 - (t - 1) * (t - 1)));
}

/**
 * @brief Easing function: Cubic easing out.
 * @param t The time factor (0.0 to 1.0).
 * @return The eased factor.
 */
inline float ease_out_cubic(float t) {
  float u = 1 - t;
  return 1 - u * u * u;
}

/**
 * @brief Elastic easing out. Overshoots 1 within the interval.
 * @param t The time factor (0.0 to 1.0).
 * @return The eased factor.
 */
inline float ease_out_elastic(float t) {
  const float C4 = (2 * PI_F) / 3;
  // Endpoint guards: pin exactly 0/1 and floor at 0 (2^(-10t) explodes for t < 0).
  return t <= 0.0f ? 0.0f
         : t == 1.0f
             ? 1.0f
             : exp2f(-10.0f * t) * sinf((t * 10.0f - 0.75f) * C4) + 1.0f;
}

} // namespace math

/** @brief Pairs each preview easing name with its math function.
 * @param X Macro accepting the name and function. */
#define HS_EASING_LIST(X)                                                      \
  X(LINEAR, ease_linear)                                                       \
  X(EASE_IN_SIN, ease_in_sin)                                                  \
  X(EASE_OUT_SIN, ease_out_sin)                                                \
  X(EASE_IN_OUT_SIN, ease_in_out_sin)                                          \
  X(EASE_IN_CUBIC, ease_in_cubic)                                              \
  X(EASE_OUT_CUBIC, ease_out_cubic)                                            \
  X(EASE_IN_OUT_CUBIC, ease_in_out_cubic)                                      \
  X(EASE_IN_CIRC, ease_in_circ)                                                \
  X(EASE_OUT_CIRC, ease_out_circ)                                              \
  X(EASE_OUT_EXPO, ease_out_expo)                                              \
  X(EASE_OUT_ELASTIC, ease_out_elastic)
