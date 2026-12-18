/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file ribbon.h
 * @brief Ribbon profiles, edge trim and crossing composition. */
#include <cmath>
#include <cstdint>
#include "core/math/scalar_kernels.h"
#include "core/memory.h"

namespace Pattern {
/** @brief Ribbon cross-section and stroke profile of spherical knotwork. */
enum class KnotworkProfile : uint8_t {
  SOLID,
  HOLLOW,
  CARVED,
  CALLIGRAPHIC,
  BEADED
};

namespace ribbon {
/** @brief Field value and alpha coverage at a ribbon crossing. */
struct Sample {
  float value;                 ///< Foreground field value in [0, 1].
  float coverage;              ///< Foreground alpha coverage in [0, 1].
  float under_value = 0.0f;    ///< First underlay field value in [0, 1].
  float under_coverage = 0.0f; ///< First underlay alpha coverage in [0, 1].
  /// First underlay crossing transmission applied at full foreground opacity.
  float under_transmission = 1.0f;
  float under2_value = 0.0f;    ///< Second underlay field value in [0, 1].
  float under2_coverage = 0.0f; ///< Second underlay alpha coverage in [0, 1].
  /// Second underlay crossing transmission from foreground in [0, 1].
  float under2_trans0 = 1.0f;
  /// Second underlay crossing transmission from first underlay in [0, 1].
  float under2_trans1 = 1.0f;
  /// Equal-height blend factor in [0, 1]; 1 for height-ordered crossings.
  float top_z_blend = 1.0f;
  float under3_value = 0.0f;    ///< Third underlay field value in [0, 1].
  float under3_coverage = 0.0f; ///< Third underlay alpha coverage in [0, 1].
  float under3_trans0 = 1.0f; ///< Third underlay transmission from foreground.
  float under3_trans1 =
      1.0f; ///< Third underlay transmission from first underlay.
  float under3_trans2 =
      1.0f; ///< Third underlay transmission from second underlay.
};

/** @brief Applies palette-relative ribbon trim.
 * @param value Palette coordinate.
 * @param border Trim width.
 * @param d Transverse distance in ribbon radii.
 * @return Trimmed palette coordinate. */
HS_FLASH_MEMBER inline float border_value(float value, float border, float d) {
  const float accent = value < 0.5f ? 0.96f : 0.04f;
  const float edge = 0.89f - 0.72f * border;
  const float mix = math::smooth_ramp(edge - 0.07f, edge + 0.07f, d);
  return value + (accent - value) * mix;
}

/// Width multiplier and bead intensity along a stroke.
struct StrandProfile {
  float scale; ///< Width multiplier.
  float bead;  ///< Bead intensity.
};
/** @brief Local stroke width and bead intensity at curve parameter t.
 * @param style Stroke profile.
 * @param t Curve progress.
 * @return Width and bead intensity. */
inline StrandProfile profile(KnotworkProfile style, float t) {
  if (style == KnotworkProfile::SOLID || style == KnotworkProfile::HOLLOW ||
      style == KnotworkProfile::CARVED)
    return {1.0f, 0.0f};
  if (style == KnotworkProfile::CALLIGRAPHIC)
    return {0.55f + 0.55f * sinf(math::PI_F * t), 0.0f};
  const float bead = 0.5f + 0.5f * cosf(math::TWO_PI_F * 4.0f * t);
  return {0.45f + 0.60f * bead, bead};
}
/** @brief Stroke opacity including the hollow profile's inner edge.
 * @param style Stroke profile.
 * @param inner_i Start of the edge fade.
 * @param outer_i Stroke radius.
 * @param distance Distance to centerline.
 * @param hole Hollow mask at covered points.
 * @return Stroke opacity. */
inline float coverage(KnotworkProfile style, float inner_i, float outer_i,
                      float distance, float &hole) {
  if (distance >= outer_i)
    return 0.0f;
  const float outer_edge =
      distance <= inner_i
          ? 1.0f
          : fminf(1.0f, math::quintic_kernel((outer_i - distance) /
                                             (outer_i - inner_i)));
  float a_i = outer_edge;
  hole = 1.0f;
  if (style == KnotworkProfile::HOLLOW) {
    hole = math::smooth_ramp(outer_i * 0.28f, outer_i * 0.48f, distance);
    a_i = outer_edge * hole;
  }
  return a_i;
}
/** @brief Palette coordinate across a ribbon.
 * @param style Stroke profile.
 * @param profile Local width and bead intensity.
 * @param norm_d Distance in stroke radii.
 * @param hole Hollow mask.
 * @return Palette coordinate. */
inline float value(KnotworkProfile style, StrandProfile profile, float norm_d,
                   float hole) {
  if (style == KnotworkProfile::HOLLOW)
    return 0.75f + 0.25f * hole;
  else if (style == KnotworkProfile::CARVED)
    return 1.0f - 0.85f * norm_d;
  else if (style == KnotworkProfile::BEADED)
    return 0.65f + 0.35f * profile.bead;
  else
    return 1.0f - 0.25f * norm_d;
}
/** @brief Shadow strength at a crossing.
 * @param dz Signed elevation difference.
 * @return Shadow strength in [0, 1]. */
HS_HOT_INLINE inline float transmission_strength(float dz) {
  return hs::clamp(dz * 1.25f, 0.0f, 1.0f);
}

/// Fraction of the shadow span occupied by the underpass fade.
inline constexpr float SHADOW_GAP = 0.35f;

/** @brief Lower strand transmission at a known shadow strength.
 * @param strength Shadow strength in [0, 1].
 * @param distance Distance to upper centerline.
 * @param inner Start of the upper edge fade.
 * @param outer Upper stroke radius.
 * @param inv_span Reciprocal shadow width.
 * @return Lower opacity multiplier. */
HS_HOT_INLINE inline float transmission_at_strength(float strength,
                                                    float distance, float inner,
                                                    float outer,
                                                    float inv_span) {
  const float core = inner * 0.20f + outer * 0.65f;
  const float progress =
      1.0f - hs::clamp((distance - core) * inv_span, 0.0f, 1.0f);
  return 1.0f - strength * (1.0f - math::underpass_alpha(progress, SHADOW_GAP));
}

/** @brief Lower strand transmission at a crossing with elevation difference dz.
 * @param dz Signed elevation difference.
 * @param distance Distance to upper centerline.
 * @param inner Start of the upper edge fade.
 * @param outer Upper stroke radius.
 * @param inv_span Reciprocal shadow width.
 * @return Lower opacity multiplier. */
inline float transmission(float dz, float distance, float inner, float outer,
                          float inv_span) {
  return transmission_at_strength(transmission_strength(dz), distance, inner,
                                  outer, inv_span);
}
/** @brief Visible layers ordered by elevation, with symmetric weights at equal height.
 * @param top_val Upper palette coordinate.
 * @param top_a Upper opacity.
 * @param bot_val Lower palette coordinate.
 * @param bot_a Unshadowed lower opacity.
 * @param dz Elevation difference.
 * @param transmission Crossing transmission factor applied at full upper opacity.
 * @return Visible ribbon layers. */
inline Sample compose(float top_val, float top_a, float bot_val, float bot_a,
                      float dz, float transmission = 1.0f) {
  if (bot_a <= 0.0f)
    return top_a > 0.0f ? Sample{top_val, top_a} : Sample{0.0f, 0.0f};
  if (top_a <= 0.0f) {
    if (transmission < 1.0f)
      return Sample{top_val, 0.0f, bot_val, bot_a, transmission};
    return Sample{bot_val, bot_a};
  }
  const float z_blend = math::smooth_ramp(0.0f, 0.25f, fabsf(dz));
  if (z_blend < 1.0f && fabsf(top_val - bot_val) <= 1.0e-4f)
    return {top_val, top_a + bot_a * transmission * (1.0f - top_a)};
  return {top_val, top_a, bot_val, bot_a, transmission,
          0.0f,    0.0f,  1.0f,    1.0f,  z_blend};
}
} // namespace ribbon
} // namespace Pattern
