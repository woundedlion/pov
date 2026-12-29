/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file ripple.h
 * @brief Spherical Ricker-wavelet geometry and ordered wave composition. */

#include "core/math/3dmath.h"
#include <algorithm>
#include <array>

namespace RippleKernel {

/** @brief Wave amplitudes at or below this threshold have no displacement. */
inline constexpr float NEGLIGIBLE_AMPLITUDE = 0.001f;

/** @brief Keep-out radius around both poles, in radians; a radial step that
 *         ends inside it is a pole crossing. */
inline constexpr float POLE_EXCLUSION = 0.01f;

/** @brief Wavelet support radius in half-widths. */
inline constexpr float SUPPORT_HALF_WIDTHS = 2.0f;

/** @brief Instantaneous wave parameters and cached cosine support. */
struct Wave {
  math::Vector center;    ///< Unit source direction.
  float amplitude = 0.0f; ///< Peak angular amplitude in radians; non-negative.
  float phase = 0.0f;     ///< Wavefront distance in radians.
  float decay = 5.0f;     ///< Spatial decay rate.
  float thickness = 1.0f; ///< Wavelet thickness in radians.
  float cos_near = 1.0f;  ///< Upper cosine support bound.
  float cos_far = -1.0f;  ///< Lower cosine support bound.

  /** @brief Returns the wavelet half-width, floored at 0.001 radians.
   * @return Half-width in radians. */
  float half_width() const { return fmaxf(thickness * 0.5f, 0.001f); }

  /** @brief Refreshes the cosine support bounds from phase and thickness. */
  void sync() {
    const float reach = half_width() * SUPPORT_HALF_WIDTHS;
    float d_min = hs::clamp(phase - reach, 0.0f, math::PI_F);
    float d_max = hs::clamp(phase + reach, 0.0f, math::PI_F);
    cos_near = cosf(d_min);
    cos_far = cosf(d_max);
  }
};

/** @brief Largest angle evaluated with the truncated quaternion series. */
inline constexpr float SMALL_ANGLE_MAX = 0.15f;
/** @brief Minimum squared radial axis length for grouped rotation. */
inline constexpr float GROUP_MIN_AXIS_SQ = 1e-4f;
/** @brief Maximum squared-length deviation from unity for grouped rotation. */
inline constexpr float GROUP_UNIT_SLACK = 1e-4f;
/** @brief Largest radial-group rotation evaluated with sine/cosine series. */
inline constexpr float GROUP_ROTATION_POLYNOMIAL_MAX = 0.5f;

/** @brief Tests exact center identity.
 * @param a First center.
 * @param b Second center.
 * @return Whether all components match. */
HS_HOT_INLINE inline bool same_center(const math::Vector &a,
                                      const math::Vector &b) {
  return a.x == b.x && a.y == b.y && a.z == b.z;
}

/** @brief Includes a wave's support in a cosine-band union.
 * @param near Upper cosine bound to extend.
 * @param far Lower cosine bound to extend.
 * @param wave Wave whose support is included. */
HS_HOT_INLINE inline void include_support(float &near, float &far,
                                          const Wave &wave) {
  near = fmaxf(near, wave.cos_near);
  far = fminf(far, wave.cos_far);
}

/** @brief Tests the closed cosine support band.
 * @param wave Wave support bounds.
 * @param cosine Cosine of the source distance.
 * @return Whether the cosine lies within the support. */
HS_HOT_INLINE inline bool contains(const Wave &wave, float cosine) {
  return !(cosine > wave.cos_near || cosine < wave.cos_far);
}

/** @brief Evaluates the wavelet at an angular distance and phase.
 * @param wave Wave shape and amplitude.
 * @param distance Source distance in radians.
 * @param phase Wavefront distance in radians.
 * @param half_width Prepared wavelet half-width.
 * @return Signed angular displacement. */
HS_HOT_INLINE inline float angle_at_distance(const Wave &wave, float distance,
                                             float phase, float half_width) {
  float dist_from_peak = distance - phase;
  float t = (dist_from_peak / half_width) * 2.0f;
  return wave.amplitude * (1.0f - t * t) *
         math::fast_expf(-0.5f * t * t - wave.decay * distance);
}

/** @brief Evaluates the wavelet using its authored half-width.
 * @param wave Wave kernel controls.
 * @param distance Angular distance from the center.
 * @param phase Wave front angle.
 * @return Signed rotation angle in radians. */
HS_HOT_INLINE inline float angle_at_distance(const Wave &wave, float distance,
                                             float phase) {
  return angle_at_distance(wave, distance, phase, wave.half_width());
}

/** @brief Applies the full quaternion rotation for large ripple angles.
 * @param v Direction to rotate.
 * @param axis Unit rotation axis.
 * @param theta Rotation angle in radians.
 * @return Rotated direction. */
HS_SIZE_FLASH_MEMBER inline math::Vector
rotate_large(const math::Vector &v, const math::Vector &axis, float theta) {
  return math::rotate(v, math::make_rotation(axis, theta));
}

/** @brief Rotates around a normalized axis with the ripple angle policy.
 * @param v Direction to rotate.
 * @param axis Unit rotation axis.
 * @param theta Signed rotation in radians.
 * @return Rotated direction. */
HS_HOT_INLINE inline math::Vector
rotate(const math::Vector &v, const math::Vector &axis, float theta) {
  if (fabsf(theta) <= SMALL_ANGLE_MAX) {
    float h = 0.5f * theta;
    float h2 = h * h;
    float s = h * (1.0f - h2 * (1.0f / 6.0f));
    float c = 1.0f - h2 * (0.5f - h2 * (1.0f / 24.0f));
    return math::rotate(v, math::Quaternion(c, s * axis));
  }
  return rotate_large(v, axis, theta);
}

/** @brief Applies one wave at a known distance without testing its support.
 * @param v Direction to displace.
 * @param wave Wave shape and center.
 * @param distance Source distance in radians.
 * @param phase Wavefront distance in radians.
 * @return Displaced direction, or the input at a degenerate axis. */
HS_HOT_INLINE inline math::Vector transform_at_distance(const math::Vector &v,
                                                        const Wave &wave,
                                                        float distance,
                                                        float phase) {
  const float theta = angle_at_distance(wave, distance, phase);
  math::Vector axis = math::cross(wave.center, v);
  float len_sq = math::dot(axis, axis);
  if (len_sq > 1e-6f) {
    axis = axis * (1.0f / sqrtf(len_sq));
    return rotate(v, axis, theta);
  }
  return v;
}

/** @brief Applies one wave after amplitude and cosine support rejection.
 * @param v Direction to displace.
 * @param wave Wave shape, center and support.
 * @return Displaced direction. */
HS_HOT_INLINE inline math::Vector transform(const math::Vector &v,
                                            const Wave &wave) {
  if (wave.amplitude <= NEGLIGIBLE_AMPLITUDE)
    return v;
  float cos_d = math::dot(v, wave.center);
  if (!contains(wave, cos_d))
    return v;
  float d = math::fast_acos(cos_d);
  return transform_at_distance(v, wave, d, wave.phase);
}

/** @brief Net radial rotation and travel; negative travel marks a pole crossing. */
struct RadialTransfer {
  float angle = 0.0f; ///< Signed net rotation in radians.
  float path = 0.0f;  ///< Absolute angular travel.
};

/** @brief Angular support band and wavelet half-width of one wave. */
struct AngularSupport {
  float near;       ///< Minimum radial distance, in radians.
  float far;        ///< Maximum radial distance, in radians.
  float half_width; ///< Wavelet half-width, in radians.

  /** @brief Computes the angular band that can contain the wavelet.
   * @param wave Wave kernel controls.
   * @return Support endpoints and half-width, in radians. */
  static AngularSupport prepare(const Wave &wave) {
    const float half = wave.half_width();
    const float reach = SUPPORT_HALF_WIDTHS * half;
    return {wave.phase - reach, wave.phase + reach, half};
  }
};

/** @brief Advances one angularly supported wave, rejecting pole crossings.
 * @param wave Wave shape and support.
 * @param distance Current radial distance, updated in place.
 * @param angle Accumulated signed rotation.
 * @param path Accumulated absolute angular travel.
 * @param track_path Whether to accumulate travel.
 * @param prepared Optional precomputed angular support.
 * @return Whether the resulting distance avoids both poles. */
HS_HOT_INLINE inline bool
radial_step(const Wave &wave, float &distance, float &angle, float &path,
            bool track_path, const AngularSupport *prepared = nullptr) {
  const auto support = prepared ? *prepared : AngularSupport::prepare(wave);
  if (wave.amplitude <= NEGLIGIBLE_AMPLITUDE || distance < support.near ||
      distance > support.far)
    return true;
  const float theta =
      angle_at_distance(wave, distance, wave.phase, support.half_width);
  if (theta == 0.0f)
    return true;
  distance += theta;
  if (!(distance > POLE_EXCLUSION && distance < math::PI_F - POLE_EXCLUSION))
    return false;
  angle += theta;
  if (track_path)
    path += fabsf(theta);
  return true;
}

/** @brief Resolves a same-center wave sequence in radial coordinates.
 * @tparam WaveAt Inline accessor returning a wave reference.
 * @param distance Initial source distance in radians.
 * @param wave_at Wave accessor in composition order.
 * @param count Number of waves.
 * @return Net rotation and travel, with negative travel on a pole crossing. */
template <typename WaveAt>
HS_HOT_INLINE inline RadialTransfer
radial_transfer(float distance, const WaveAt &wave_at, uint8_t count) {
  RadialTransfer result;
  for (uint8_t i = 0; i < count; ++i)
    if (!radial_step(wave_at(i), distance, result.angle, result.path, true))
      return {0.0f, -1.0f};
  return result;
}

/** @brief Applies a grouped rotation when its axis and unit-vector bounds hold.
 * @param start Initial unit direction.
 * @param center Common wave center.
 * @param angle Net rotation in radians.
 * @param output Receives the rotated direction on success.
 * @return Whether the axis and unit-vector bounds hold. */
HS_HOT_ITCM_MEMBER inline bool rotate_group(const math::Vector &start,
                                            const math::Vector &center,
                                            float angle, math::Vector &output) {
  const math::Vector cross = math::cross(center, start);
  const float cross_sq = math::dot(cross, cross);
  if (!(cross_sq >= GROUP_MIN_AXIS_SQ) ||
      !(fabsf(math::dot(start, start) - 1.0f) <= GROUP_UNIT_SLACK))
    return false;
  const math::Vector axis = cross * (1.0f / sqrtf(cross_sq));
  if (fabsf(angle) <= GROUP_ROTATION_POLYNOMIAL_MAX) {
    float cosine, sinc;
    math::small_arc_cos_sinc(angle * angle, cosine, sinc);
    const float sine = angle * sinc;
    output = start * cosine + math::cross(axis, start) * sine;
  } else
    output = rotate(start, axis, angle);
  return true;
}

/** @brief Rotates a radial-table sample along its normalized tangent.
 * @param start Initial unit direction.
 * @param center Common wave center.
 * @param distance_cos Dot product of center and start.
 * @param angle Net rotation in radians.
 * @param output Receives the rotated direction on success.
 * @return Whether the axis and unit-vector bounds hold. */
HS_HOT_INLINE inline bool rotate_radial_group(const math::Vector &start,
                                              const math::Vector &center,
                                              float distance_cos, float angle,
                                              math::Vector &output) {
  if (fabsf(angle) > GROUP_ROTATION_POLYNOMIAL_MAX)
    return rotate_group(start, center, angle, output);
  const float start_sq = math::dot(start, start);
  if (!(fabsf(start_sq - 1.0f) <= GROUP_UNIT_SLACK))
    return false;
  const auto tangent = start * distance_cos - center * start_sq;
  const float length_sq = math::dot(tangent, tangent);
  if (!(length_sq >= 2.0f * GROUP_MIN_AXIS_SQ))
    return rotate_group(start, center, angle, output);
  float cosine, sinc;
  math::small_arc_cos_sinc(angle * angle, cosine, sinc);
  output =
      start * cosine + tangent * (angle * sinc * math::fast_rsqrt(length_sq));
  return true;
}

/** @brief Applies waves sequentially and measures their actual angular travel.
 * @tparam Result Carrier with sphere and path_length members.
 * @tparam WaveAt Inline accessor returning a wave by value or reference.
 * @param input Initial direction.
 * @param wave_at Wave accessor in composition order.
 * @param count Number of waves.
 * @param track_path Whether to accumulate travel.
 * @return Displaced direction and angular travel. */
template <typename Result, typename WaveAt>
HS_HOT_INLINE inline Result sequential(const math::Vector &input,
                                       const WaveAt &wave_at, uint8_t count,
                                       bool track_path) {
  Result result{input, 0.0f};
  for (uint8_t index = 0; index < count; ++index) {
    const math::Vector start = result.sphere;
    result.sphere = transform(start, wave_at(index));
    if (track_path) {
      const math::Vector cross = math::cross(start, result.sphere);
      result.path_length += atan2f(sqrtf(math::dot(cross, cross)),
                                   math::dot(start, result.sphere));
    }
  }
  return result;
}

/** @brief Conservative cosine band of consecutive waves with one center. */
struct GroupSupport {
  float near = -2.0f; ///< Upper cosine bound, including angular error.
  float far = 2.0f;   ///< Lower cosine bound, including angular error.
  uint8_t end = 0;    ///< First wave index after the group.
};

/** @brief Composes consecutive same-center waves in one radial basis.
 * @tparam Result Carrier with sphere and path_length members.
 * @tparam WaveAt Inline accessor returning a wave reference.
 * @tparam Fallback Inline callable resolving the original input sequentially.
 * @param input Initial direction.
 * @param wave_at Wave accessor in composition order.
 * @param count Number of waves.
 * @param track_path Whether to accumulate travel.
 * @param fallback Resolver used when radial composition is invalid.
 * @param support Optional prepared support bands, one per consecutive center.
 * @param angular Optional prepared support and width for each wave.
 * @return Displaced direction and angular travel. */
template <typename Result, typename WaveAt, typename Fallback>
HS_HOT_INLINE inline Result grouped(const math::Vector &input,
                                    const WaveAt &wave_at, uint8_t count,
                                    bool track_path, const Fallback &fallback,
                                    const GroupSupport *support = nullptr,
                                    const AngularSupport *angular = nullptr) {
  Result result{input, 0.0f};
  uint8_t index = 0;
  while (index < count) {
    const math::Vector start = result.sphere;
    const math::Vector center = wave_at(index).center;
    const float distance_cos = hs::clamp(math::dot(center, start), -1.0f, 1.0f);
    uint8_t end = count;
    if (support) {
      const auto &band = *support++;
      end = band.end;
      if (distance_cos > band.near || distance_cos < band.far) {
        index = end;
        continue;
      }
    }
    float distance = math::fast_acos(distance_cos);
    float total_angle = 0.0f;
    do {
      const auto *bounds = angular ? &angular[index] : nullptr;
      if (!radial_step(wave_at(index++), distance, total_angle,
                       result.path_length, track_path, bounds))
        return fallback();
    } while (index < end &&
             (support || same_center(wave_at(index).center, center)));
    if (total_angle != 0.0f &&
        !rotate_group(start, center, total_angle, result.sphere))
      return fallback();
  }
  return result;
}

/** @brief Samples neighboring nodes from two radial-transfer curves.
 * @tparam Samples Number of radial nodes per curve, at least two.
 * @param previous Previous endpoint curve.
 * @param current Current endpoint curve.
 * @param distance Source distance in radians.
 * @param fraction Temporal interpolation fraction.
 * @param track_path Whether to interpolate travel.
 * @param output Receives the interpolated transfer on success.
 * @param valid_cells Optional Samples-1 validity bytes matching finalized curves.
 * @param shift Phase-aligned grid offset in cells.
 * @return Whether the distance and neighboring nodes are valid. */
template <size_t Samples>
  requires(Samples >= 2)
HS_HOT_INLINE inline bool
sample_transfer(const std::array<RadialTransfer, Samples> &previous,
                const std::array<RadialTransfer, Samples> &current,
                float distance, float fraction, bool track_path,
                RadialTransfer &output, const uint8_t *valid_cells = nullptr,
                float shift = 0.0f) {
  const float position = distance * ((Samples - 1) / math::PI_F) + shift;
  if (!(position >= 0.0f && position <= Samples - 1))
    return false;
  const size_t low_index = std::min(static_cast<size_t>(position), Samples - 2);
  const float weight = position - low_index;
  const auto &a = previous[low_index];
  const auto &b = previous[low_index + 1];
  const auto &c = current[low_index];
  const auto &d = current[low_index + 1];
  if (valid_cells
          ? !valid_cells[low_index]
          : (a.path < 0.0f || b.path < 0.0f || c.path < 0.0f || d.path < 0.0f))
    return false;
  output.angle = hs::lerp(hs::lerp(a.angle, b.angle, weight),
                          hs::lerp(c.angle, d.angle, weight), fraction);
  if (track_path)
    output.path = hs::lerp(hs::lerp(a.path, b.path, weight),
                           hs::lerp(c.path, d.path, weight), fraction);
  return true;
}

/** @brief One wave in a consecutive same-center group.
 * @details Only the first entry holds valid `near`, `far` and `end` bounds. */
template <typename Params> struct EndpointGroup {
  const Params *params = nullptr; ///< Wave in spawn order.
  float near = 0.0f;              ///< Upper cosine bound of the group.
  float far = 0.0f;               ///< Lower cosine bound of the group.
  int end = 0;                    ///< Exclusive end of the group.
};

/** @brief Appends one active wave to caller-owned endpoint group storage.
 * @tparam Params Wave parameter type.
 * @param waves Caller-owned storage with room for another wave.
 * @param count Current wave count, incremented in place.
 * @param first First wave of the current group, updated for a new center.
 * @param params Wave parameters retained by reference. */
template <typename Params>
HS_HOT_INLINE inline void append_endpoint(EndpointGroup<Params> *waves,
                                          int &count, int &first,
                                          const Params &params) {
  auto &wave = waves[count];
  wave.params = &params;
  if (count == 0 || !same_center(params.center, waves[first].params->center)) {
    first = count;
    wave.near = params.cos_near;
    wave.far = params.cos_far;
  } else
    include_support(waves[first].near, waves[first].far, params);
  waves[first].end = ++count;
}

/** @brief Rejects endpoint groups, then applies surviving waves sequentially.
 * @tparam Params Wave parameter type.
 * @tparam OnGroup Inline group-visit observer.
 * @tparam OnWave Inline individual-band observer.
 * @param v Initial direction.
 * @param waves Consecutive same-center wave groups.
 * @param count Number of waves.
 * @param on_group Observer called for each group support test.
 * @param on_wave Observer called for each individual support test.
 * @return Displaced direction. */
template <typename Params, typename OnGroup, typename OnWave>
HS_HOT_INLINE inline math::Vector
sequential_groups(math::Vector v, const EndpointGroup<Params> *waves, int count,
                  const OnGroup &on_group, const OnWave &on_wave) {
  for (int first = 0; first < count;) {
    const auto &group = waves[first];
    const float cosine = math::dot(v, group.params->center);
    on_group();
    if (cosine <= group.near && cosine >= group.far) {
      for (int k = first; k < group.end; ++k) {
        const auto &p = *waves[k].params;
        const float c = k == first ? cosine : math::dot(v, p.center);
        on_wave();
        if (!contains(p, c))
          continue;
        v = transform_at_distance(v, p, math::fast_acos(c), p.phase);
      }
    }
    first = group.end;
  }
  return v;
}

} // namespace RippleKernel
