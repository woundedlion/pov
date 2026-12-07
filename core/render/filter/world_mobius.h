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
#include "core/render/placement.h"
#include "core/render/spacetime/surface.h"

/**
 * @file world_mobius.h
 * @brief Filter::World::Mobius: stereographically projects, applies a live
 * Mobius map, and re-emits on the sphere.
 */

namespace Filter {
namespace World {

/**
 * @brief Applies a Mobius transformation to 3D points.
 * @details Borrows a Render::MobiusPlacement the effect advances once per
 * frame. Explicit-time draws follow its interval; ordinary plots apply its
 * committed endpoint.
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
   * @brief Borrows a persistent Mobius placement.
   * @param placement Component owning the frame's interval.
   */
  Mobius(const Render::MobiusPlacement &placement) : interval(placement) {}
  Mobius(const Render::MobiusPlacement &&) = delete;

  /** @brief The borrowed placement component.
   * @return The component. */
  const Render::MobiusPlacement &placement() const { return interval; }

  /**
   * @brief Applies the committed endpoint map.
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
    pass(math::mobius_transform(v, interval.end()), color, age, alpha);
  }

  /** @brief Maps a point at an explicit frame fraction.
   * @param v Unit source point.
   * @param t Frame fraction in [0, 1].
   * @return @p v under Render::MobiusPlacement::params_at(). */
  HS_HOT_FLASH_MEMBER math::Vector at_time(const Canvas &,
                                           const math::Vector &v, float t) {
    return math::mobius_transform(v, interval.params_at(t));
  }

  /** @brief The parameters at an explicit frame fraction.
   * @param t Frame fraction in [0, 1].
   * @return Render::MobiusPlacement::params_at(). */
  math::MobiusParams params_at(const Canvas &, float t) const {
    return interval.params_at(t);
  }

  /** @brief The stage prepared at a frame fraction, for a scan's pullback.
   * @param t Frame fraction in [0, 1].
   * @return The map at_time() applies at @p t, with its inverse. */
  HS_FLASH_MEMBER Render::PlacedMobius pullback_at(const Canvas &,
                                                   float t) const {
    return interval.at(t);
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
  const Render::MobiusPlacement &interval; ///< Borrowed interval owner.
};

} // namespace World
} // namespace Filter
