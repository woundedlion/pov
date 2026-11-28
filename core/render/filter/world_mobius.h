/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/render/filter/pipeline.h"
#include "core/math/mobius.h"
#include "core/math/geometry.h"
#include "core/color/color.h"
#include "core/render/canvas.h"
#include "core/render/spacetime/surface.h"

/**
 * @file world_mobius.h
 * @brief Filter::World::Mobius: stereographically projects, applies a live
 * Mobius map, and re-emits on the sphere.
 */

namespace Filter {
namespace World {

/** @brief Inverse of a Mobius transformation, with its forward stretch. */
struct MobiusPullback {
  math::MobiusParams forward; ///< The map being inverted.
  math::MobiusParams inverse; ///< Its inverse.

  /** @brief Inverts a map.
   * @param map Nondegenerate Mobius coefficients. */
  explicit MobiusPullback(const math::MobiusParams &map)
      : forward(map), inverse(map.d, map.b * math::Complex(-1.0f, 0.0f),
                              map.c * math::Complex(-1.0f, 0.0f), map.a) {}

  /** @brief The point the map sends to a point.
   * @param v Unit output point.
   * @return Its unit preimage. */
  math::Vector pull_back(const math::Vector &v) const {
    return math::mobius_transform(v, inverse);
  }

  /** @brief The map's arc stretch at an input point.
   * @param v Unit input point.
   * @return math::mobius_stretch() of the map at @p v. */
  float stretch(const math::Vector &v) const {
    return math::mobius_stretch(v, forward);
  }
};

/**
 * @brief Applies a Mobius transformation to 3D points.
 * @details Explicit-time draws follow the geodesic from the parameters of the
 * previous frame's timed draws to the current ones. Ordinary plots apply the
 * current parameters.
 */
class Mobius : public Is3D {
public:
  /// Stereographic projection assumes unit points.
  static constexpr bool requires_unit_world_input = true;
  /**
   * @brief The map is non-rigid, so the effect must render the full canvas.
   */
  static constexpr bool crosses_segments = true;
  /// Evaluates the parameter path over a frame.
  static constexpr bool has_temporal_motion = true;
  /**
   * @brief Binds the filter to a live Mobius parameter set.
   * @param params Mobius transform parameters applied per point.
   */
  Mobius(const math::MobiusParams &params) : params(params) {}
  Mobius(const math::MobiusParams &&) = delete;
  /**
   * @brief Stereographically projects, applies the Mobius map, and re-emits.
   * @param v World-space point on the unit sphere.
   * @param color Source color, forwarded unchanged.
   * @param age Temporal age channel (frames), forwarded unchanged.
   * @param alpha Blend alpha in [0, 1], forwarded unchanged.
   * @tparam PassFnT Downstream callback type.
   * @param pass Downstream 3D callback.
   */
  template <typename PassFnT>
  void plot(const math::Vector &v, const ::Pixel &color, float age, float alpha,
            PassFnT &&pass) {
    pass(math::mobius_transform(v, params), color, age, alpha);
  }

  /** @brief Maps a point at an explicit frame fraction.
   * @param cv Canvas identifying the frame.
   * @param v Unit source point.
   * @param t Frame fraction in [0, 1].
   * @return @p v under the parameters at @p t: the current ones at 1, on a
   *         flat surface, or when no timed draw ran the frame before; else
   *         the geodesic between the previous frame's last parameters and the
   *         current ones. */
  HS_HOT_FLASH_MEMBER math::Vector at_time(const Canvas &cv,
                                           const math::Vector &v, float t) {
    return math::mobius_transform(v, params_at(cv, t));
  }

  /** @brief The parameters at an explicit frame fraction.
   * @param cv Canvas identifying the frame.
   * @param t Frame fraction in [0, 1].
   * @return The parameters at_time() maps by at @p t. */
  HS_HOT_FLASH_MEMBER math::MobiusParams params_at(const Canvas &cv, float t) {
    if (Spacetime::flat_surface())
      return params;
    const math::MobiusArc &frame_path = path(cv);
    if (t >= 1.0f)
      return params;
    return frame_path.sample(t);
  }

  /** @brief The stage's inverse at a frame fraction, for a scan's pullback.
   * @param cv Canvas identifying the frame.
   * @param t Frame fraction in [0, 1].
   * @return The inverse of the map at_time() applies at @p t. */
  HS_FLASH_MEMBER MobiusPullback pullback_at(const Canvas &cv, float t) {
    return MobiusPullback(params_at(cv, t));
  }

  /** @brief Plots under the parameters at an explicit fraction.
   * @param cv Canvas identifying the frame.
   * @param v Unit source point.
   * @param color Source color.
   * @param age Age register.
   * @param alpha Source opacity.
   * @param t Frame fraction.
   * @param pass Downstream world continuation. */
  template <typename PassFnT>
  void plot_at(Canvas &cv, const math::Vector &v, const ::Pixel &color,
               float age, float alpha, float t, PassFnT &&pass) {
    pass(at_time(cv, v, t), color, age, alpha);
  }

private:
  /** @brief The frame's parameter path, rebuilt when the frame or the
   *         parameters change.
   * @param cv Canvas identifying the frame.
   * @return Geodesic from the frame's start parameters to the current ones. */
  HS_FLASH_MEMBER const math::MobiusArc &path(const Canvas &cv) {
    const uint32_t frame = cv.frame_number();
    if (!seen || frame != path_frame) {
      start = seen && frame == path_frame + 1 ? end : params;
      path_frame = frame;
      seen = true;
    } else if (math::mobius_identical(end, params)) {
      return arc;
    }
    end = params;
    arc = math::MobiusArc(start, end);
    return arc;
  }

  const math::MobiusParams &params; /**< Live Mobius transform parameters. */
  math::MobiusParams start;         ///< Parameters at the frame's start.
  math::MobiusParams end;           ///< Parameters the path ends at.
  math::MobiusArc arc{{}, {}};      ///< Path from start to end.
  uint32_t path_frame = 0;          ///< Frame the path serves.
  bool seen = false;                ///< A timed draw has built a path.
};

} // namespace World
} // namespace Filter
