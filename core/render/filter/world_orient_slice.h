/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/animation/orientation.h"
#include <span>
#include <type_traits>
#include "core/render/filter/world_orient.h"
#include "core/math/geometry.h"
#include "core/color/color.h"

/**
 * @file world_orient_slice.h
 * @brief Filter::World::OrientSlice: picks an orientation from a borrowed list
 * by the point's projection onto a slicing axis.
 */

namespace Filter {
namespace World {

namespace detail {
/// Whether T is a std::span.
template <typename T> inline constexpr bool IS_SPAN = false;
/// Matches every std::span specialization.
template <typename T, std::size_t E>
inline constexpr bool IS_SPAN<std::span<T, E>> = true;
} // namespace detail

/**
 * @brief Selects an orientation from a list based on the point's projection
 * onto an axis. Useful for slicing objects with different rotations.
 */
class OrientSlice : public Is3D {
public:
  /// Axis projection assumes unit points.
  static constexpr bool requires_unit_world_input = true;
  /// Evaluates the slices' orientation histories over a frame.
  static constexpr bool has_temporal_motion = true;
  /**
   * @brief Binds the slice selector to an orientation list and a slicing axis.
   * @param orientations Candidate orientations, indexed by axis projection.
   *        Borrowed, not copied: the backing array must outlive the filter.
   * @param axis Slicing axis. Squared length must be finite and at least
   *        math::EPS_NORMALIZE_SQ. The constructor normalizes it.
   */
  OrientSlice(std::span<const math::Orientation<>> orientations,
              const math::Vector &axis)
      : enabled(true), axis(axis.normalized()), orientations(orientations) {}

  /** @brief Rejects temporary owning ranges, which the span would outlive. */
  template <typename R>
    requires(!std::is_lvalue_reference_v<R> &&
             !detail::IS_SPAN<std::remove_cvref_t<R>> &&
             std::is_constructible_v<std::span<const math::Orientation<>>, R>)
  OrientSlice(R &&, const math::Vector &) = delete;

  /**
   * @brief Selects an orientation by axis projection and re-emits the point.
   * @param v World-space point to rotate.
   * @param color Source color, forwarded unchanged.
   * @param age Incoming age (frames), forwarded unchanged.
   * @param alpha Blend alpha in [0, 1], forwarded unchanged.
   * @tparam PassFnT Downstream callback type.
   * @param pass Downstream 3D callback.
   * @details Passes through untouched when disabled or the orientation list is empty.
   */
  template <typename PassFnT>
  void plot(const math::Vector &v, const ::Pixel &color, float age, float alpha,
            PassFnT &&pass) {
    if (!enabled || orientations.empty()) {
      pass(v, color, age, alpha);
      return;
    }
    pass(math::rotate(v, slice(v).get()), color, age, alpha);
  }

  /** @brief Rotates a point by its slice's orientation at a frame fraction.
   * @param cv Canvas identifying the frame; unused.
   * @param v Unit source point; its projection selects the slice.
   * @param t Frame fraction in [0, 1].
   * @return @p v under the slice's sub-frame path at @p t, as
   *         math::Orientation::sample() evaluates it; under the current pose
   *         at @p t = 1 or on a flat surface; unrotated when disabled or
   *         without orientations. */
  HS_HOT_FLASH_MEMBER math::Vector
  at_time(const Canvas &cv, const math::Vector &v, float t) const {
    (void)cv;
    if (!enabled || orientations.empty())
      return v;
    const math::Orientation<> &orientation = slice(v);
    if (t >= 1.0f || Spacetime::flat_surface())
      return math::rotate(v, orientation.get());
    return math::rotate(v, orientation.sample(t));
  }

  /** @brief Plots under the slice's pose at an explicit fraction.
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

  /**
   * @brief Re-emits a clip-cull edge under every candidate slice's rotation.
   * @tparam FwdFn Downstream cull continuation
   *         `bool(const Vector&, const Vector&, const Basis*)`.
   * @param a,b Edge endpoints in world space (pre-rotation).
   * @param pb Optional planar basis, rotated alongside the endpoints.
   * @param forward Tail-of-pipeline cull continuation.
   * @return True if any candidate's end pose reaches the padded band.
   * @details The endpoints may fall in different slices, so every candidate is
   *          tested.
   */
  template <typename FwdFn>
  bool cull_edge(const math::Vector &a, const math::Vector &b,
                 const math::Basis *pb, FwdFn &&forward) const {
    if (!enabled || orientations.empty())
      return forward(a, b, pb);
    for (const math::Orientation<> &o : orientations) {
      if (cull_oriented_edge(o, a, b, pb, forward))
        return true;
    }
    return false;
  }

  /** @brief Largest frame rotation among candidate slices.
   * @return Angular motion padding, radians; zero when disabled. */
  HS_HOT_FLASH_MEMBER float sweep_arc() const {
    if (!enabled)
      return 0.0f;
    float bound = 0.0f;
    for (const auto &orientation : orientations)
      bound = fmaxf(bound, orientation_sweep_arc(orientation));
    return bound;
  }

  /** @brief Visits historical poses for still-raster sample spacing.
   * @param a,b Source position and tangent.
   * @param pb Optional source basis.
   * @param forward Sampling-pose visitor.
   * @return True if a visitor accepts a pose. */
  template <typename FwdFn>
  HS_HOT_FLASH_MEMBER bool
  sampling_edge(const math::Vector &a, const math::Vector &b,
                const math::Basis *pb, FwdFn &&forward) const {
    if (!enabled || orientations.empty())
      return forward(a, b, pb);
    for (const auto &orientation : orientations)
      for (int i = 0; i < orientation.length(); ++i)
        if (forward_rotated_edge(a, b, pb, orientation.get(i), forward))
          return true;
    return false;
  }

  /**
   * @brief Sets the slicing axis, renormalizing to enforce the unit-length
   * contract that the projection bucket math assumes.
   * @param a New slicing axis; squared length must be finite and at least
   *        math::EPS_NORMALIZE_SQ. Renormalized internally.
   */
  void set_axis(const math::Vector &a) { axis = a.normalized(); }

  /**
   * @brief Accesses the current (unit-length) slicing axis.
   * @return The unit axis points are projected onto to select a slice.
   */
  const math::Vector &get_axis() const { return axis; }

  /**
   * @brief Enables or disables the slice selection.
   * @param value When false, points and edges pass through unrotated.
   */
  void set_enabled(bool value) { enabled = value; }

  /**
   * @brief Reports the slice-selection enable flag.
   * @return The flag set by set_enabled(); an empty orientation list still passes through.
   */
  bool is_enabled() const { return enabled; }

private:
  /** @brief The orientation a point's axis projection selects.
   * @param v Unit point.
   * @return The slice's orientation; the list must be non-empty. */
  const math::Orientation<> &slice(const math::Vector &v) const {
    float projection = v.x * axis.x + v.y * axis.y + v.z * axis.z;
    float dot_val = hs::clamp(projection, -1.0f, 1.0f);
    float t =
        hs::clamp(1.0f - math::fast_acos(dot_val) / math::PI_F, 0.0f, 1.0f);

    size_t count = orientations.size();
    size_t idx = static_cast<size_t>(floorf(t * count));
    if (idx >= count)
      idx = count - 1;
    return orientations[idx];
  }

  bool enabled; /**< When false, the filter passes points through unrotated. */
  math::Vector
      axis; /**< Unit axis points are projected onto to select a slice. */
  std::span<const math::Orientation<>>
      orientations; /**< Candidate orientations indexed by projection; borrowed,
                         so the backing array must outlive the filter. */
};

} // namespace World
} // namespace Filter
