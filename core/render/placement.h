/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <tuple>
#include <type_traits>
#include <utility>
#include "core/animation/orientation.h"
#include "core/math/mobius.h"
#include "core/math/rotation_math.h"
#include "core/memory.h"
#include "core/render/canvas.h"
#include "core/render/spacetime/pose_table.h"
#include "core/render/spacetime/surface.h"

/**
 * @file placement.h
 * @brief Object placement from a local sphere to the display sphere: rigid
 * and Mobius components, their values prepared for one sampling time, and
 * their composition in author order.
 * @details A placement listing components `A, B` sends a local point `p` to
 * `B(A(p))` and a display point `d` back to `A^-1(B^-1(d))`, both at the same
 * frame fraction. An external placement binds its inverse before a material
 * lookup; a lookup authored in material space applies its own map.
 */

namespace Render {

/** @brief Samples an orientation at a frame fraction.
 * @param orientation Frame orientation history.
 * @param t Frame fraction in [0, 1].
 * @return Current pose at the endpoint or on a flat surface, otherwise the
 *         interpolated pose. */
HS_HOT_INLINE inline math::Quaternion
orientation_pose(const math::Orientation<> &orientation, float t) {
  if (t >= 1.0f || Spacetime::flat_surface())
    return orientation.get();
  return orientation.sample(t);
}

/** @brief Angular bound on a frame orientation path.
 * @param orientation Frame orientation history.
 * @return Upper bound on the sum of sub-frame rotation angles in radians,
 *         zero on a flat surface. */
HS_HOT_FLASH_MEMBER inline float
orientation_sweep_arc(const math::Orientation<> &orientation) {
  if (Spacetime::flat_surface())
    return 0.0f;
  const auto history = orientation.history();
  return Spacetime::history_turn(history.data(), history.size(),
                                 Spacetime::padded_dot_turn)
      .arc;
}

/** @brief A rotation prepared for one sampling time. */
struct PlacedRotation {
  static constexpr bool RIGID = true; ///< Preserves angles and lengths.
  math::Quaternion pose;              ///< Unit rotation, local to display.

  /** @brief The display point a local point lands on.
   * @param local Unit local point.
   * @return @p local turned by the pose. */
  math::Vector to_display(const math::Vector &local) const {
    return math::rotate(local, pose);
  }

  /** @brief The local point that lands on a display point.
   * @param display Unit display point.
   * @return @p display turned back by the pose. */
  math::Vector to_local(const math::Vector &display) const {
    return math::rotate(display, pose.conjugate());
  }

  /** @brief Forward angular length ratio.
   * @return 1. */
  float stretch_at_local(const math::Vector &) const { return 1.0f; }

  /** @brief The rotation as Mobius coefficients in math::mobius_transform()'s
   *         stereographic chart.
   * @return Unit-determinant coefficients mapping each point as the pose
   *         rotates it. */
  math::MobiusParams mobius() const {
    return {
        math::Complex(pose.r, -pose.v.y), math::Complex(pose.v.z, -pose.v.x),
        math::Complex(-pose.v.z, -pose.v.x), math::Complex(pose.r, pose.v.y)};
  }
};

/** @brief A nondegenerate Mobius map prepared for one sampling time. */
struct PlacedMobius {
  static constexpr bool RIGID = false; ///< Stretches arcs.
  math::MobiusParams forward;          ///< Local-to-display map.
  math::MobiusParams inverse;          ///< Its projective inverse.

  /** @brief Prepares a map and its inverse.
   * @param map Nondegenerate Mobius coefficients. */
  explicit PlacedMobius(const math::MobiusParams &map)
      : forward(range_safe(map)), inverse(math::mobius_inverse(forward)) {}

  /** @brief Largest absolute real or imaginary coefficient component.
   * @param map Coefficients in any projective scale.
   * @return Component peak. */
  static float peak_component(const math::MobiusParams &map) {
    const auto peak = [](const math::Complex &z) {
      return std::max(fabsf(z.re), fabsf(z.im));
    };
    return std::max(std::max(peak(map.a), peak(map.b)),
                    std::max(peak(map.c), peak(map.d)));
  }

  /** @brief Bounds fourth powers in cap and stretch calculations.
   * @param map Nondegenerate coefficients.
   * @return Equivalent map at a safe scale. */
  static math::MobiusParams range_safe(const math::MobiusParams &map) {
    const float peak = peak_component(map);
    if (peak >= 0x1p-16f && peak <= 0x1p24f)
      return map;
    return {map.a.re / peak, map.a.im / peak, map.b.re / peak, map.b.im / peak,
            map.c.re / peak, map.c.im / peak, map.d.re / peak, map.d.im / peak};
  }

  /** @brief The display point a local point lands on.
   * @param local Unit local point.
   * @return @p local under the forward map. */
  math::Vector to_display(const math::Vector &local) const {
    return math::mobius_transform(local, forward);
  }

  /** @brief The local point that lands on a display point.
   * @param display Unit display point.
   * @return Its unit preimage. */
  math::Vector to_local(const math::Vector &display) const {
    return math::mobius_transform(display, inverse);
  }

  /** @brief Forward angular length ratio at a local point.
   * @param local Unit local point.
   * @return math::mobius_stretch() of the forward map at @p local. */
  float stretch_at_local(const math::Vector &local) const {
    return math::mobius_stretch(local, forward);
  }

  /** @brief Bound on the map's stretch and its inverse's.
   * @return Squared Frobenius norm over determinant magnitude, at least the
   *         largest stretch of either map anywhere on the sphere. */
  float stretch_bound() const {
    const math::Complex det = forward.a * forward.d - forward.b * forward.c;
    return (forward.a.squared_magnitude() + forward.b.squared_magnitude() +
            forward.c.squared_magnitude() + forward.d.squared_magnitude()) /
           det.magnitude();
  }

  /** @brief The display cap a local cap lands on.
   * @param local Cap whose cosine lies in (-1, 1).
   * @return math::mobius_cap() of @p local under the forward map. */
  math::SphericalCap to_display(const math::SphericalCap &local) const {
    return math::mobius_cap(local, inverse);
  }

  /** @brief The map's coefficients.
   * @return The forward map. */
  const math::MobiusParams &mobius() const { return forward; }
};

/**
 * @brief Rigid placement component over a live orientation history.
 * @details at() samples the orientation's sub-frame path. A canvas-keyed pose
 * table serves column-rate rotation once init_storage() has bound its arena
 * entries.
 */
class OrientPlacement {
public:
  static constexpr bool RIGID = true; ///< Preserves angles and lengths.

  /** @brief Binds a live orientation.
   * @param orientation Orientation whose frame history drives the pose. */
  explicit OrientPlacement(const math::Orientation<> &orientation)
      : orientation(orientation) {}
  OrientPlacement(const math::Orientation<> &&) = delete;

  /** @brief Persistent bytes init_storage() reserves.
   * @param width Canvas width the poses serve.
   * @return The pose table's entries. */
  static constexpr size_t storage_bytes(int width) {
    return Spacetime::PoseTable::storage_bytes(width);
  }

  /** @brief Allocates the pose table rotate_at() and pose_table() read.
   * @param arena Persistent arena.
   * @param width Canvas width the poses serve. */
  HS_FLASH_MEMBER void init_storage(Arena &arena, int width) {
    poses.bind(arena, width);
    poses_ready = false;
  }

  /** @brief The orientation the component reads.
   * @return The live orientation. */
  const math::Orientation<> &source() const { return orientation; }

  /** @brief The committed pose.
   * @return The orientation's current pose. */
  const math::Quaternion &endpoint() const { return orientation.get(); }

  /** @brief Angular bound on the frame's pose path.
   * @return Upper bound on the sum of sub-frame rotation angles in radians,
   *         zero on a flat surface. */
  HS_HOT_FLASH_MEMBER float sweep_arc() const {
    return orientation_sweep_arc(orientation);
  }

  /** @brief The pose prepared for a frame fraction.
   * @param t Frame fraction in [0, 1].
   * @return The orientation's sub-frame path at @p t; the current pose at
   *         @p t = 1 or on a flat surface. */
  PlacedRotation at(float t) const {
    return {orientation_pose(orientation, t)};
  }

  /** @brief Rotates a point at a column-rate frame fraction.
   * @param cv Canvas identifying the frame.
   * @param v Unrotated point.
   * @param t Frame fraction in [0, 1].
   * @return The point under the frame's pose table at @p t; at @p t = 1,
   *         without rotation over the frame, or with temporal sampling
   *         disabled, under the current pose. */
  HS_HOT_INLINE math::Vector rotate_at(const Canvas &cv, const math::Vector &v,
                                       float t) {
    if (t == 1.0f || Spacetime::flat_surface() || orientation.length() == 1) {
      if (orientation.length() == 1)
        poses_ready = false;
      return math::rotate(v, orientation.get());
    }
    pose_table(cv);
    if (poses.stationary())
      return math::rotate(v, orientation.get());
    return poses.rotate(v, t);
  }

  /** @brief The frame's poses by column time.
   * @param cv Canvas identifying the frame.
   * @return The pose table, built once per frame from sub-frame history.
   *         A flat surface or single-pose history rebuilds the table
   *         from the current pose on each call. */
  HS_HOT_FLASH_MEMBER const Spacetime::PoseTable *pose_table(const Canvas &cv) {
    const bool flat = Spacetime::flat_surface();
    if (flat || !poses_ready || pose_frame != cv.frame_number() ||
        orientation.length() == 1) {
      if (flat) {
        const auto pose = orientation.get();
        poses.build(&pose, 1);
      } else {
        poses.build(orientation);
      }
      pose_frame = cv.frame_number();
      poses_ready = !flat && orientation.length() != 1;
    }
    return &poses;
  }

  /** @brief The poses a scan pulls pixel directions back through.
   * @param out Receives the orientation's sub-frame history, oldest first;
   *        Spacetime::POSE_HISTORY_CAP entries.
   * @return The pose count. */
  int pose_history(math::Quaternion *out) const {
    return Spacetime::copy_history(orientation, out);
  }

private:
  const math::Orientation<> &orientation; ///< Live orientation source.
  Spacetime::PoseTable poses; ///< Per-frame poses over arena entries.
  uint32_t pose_frame = 0;    ///< Frame the pose table was built for.
  bool poses_ready = false;   ///< The table holds pose_frame's poses.
};

/// Smallest determinant magnitude of a Mobius endpoint whose largest
/// coefficient component is scaled to 1.
inline constexpr float MOBIUS_SINGULAR_EPS = 1e-6f;

/**
 * @brief Mobius placement component owning the frame's interval.
 * @details advance() commits a snapshot of the live controls and prepares the
 * geodesic from the previously committed endpoint to it. Reads borrow that
 * immutable interval, so control edits after advance() enter the next one.
 * The interval's logarithm takes the principal sense, chosen by the sign of
 * the half-trace of the step: a step of about a half-turn has no stable
 * direction, and float noise can reverse its sense between frames.
 */
class MobiusPlacement {
public:
  static constexpr bool RIGID = false; ///< Stretches arcs.

  /** @brief Binds live controls; the interval is unset until advance() or
   *         reset().
   * @param controls Mobius coefficients the effect updates. */
  explicit MobiusPlacement(const math::MobiusParams &controls)
      : controls(controls) {}
  MobiusPlacement(const math::MobiusParams &&) = delete;

  /**
   * @brief Commits the controls as the next endpoint, once per logical
   *        animation frame, after control updates and before any draw.
   * @details The first call seeds both endpoints from the controls.
   */
  HS_LATE_FLASH_MEMBER void advance() {
    if (!seeded) {
      reset();
      return;
    }
    const math::MobiusParams next = controls;
    arc = math::MobiusArc(checked_endpoint(end_map), checked_endpoint(next));
    check_interval();
    end_map = next;
  }

  /** @brief Seeds both endpoints from the controls, for activation or a
   *         seek. */
  HS_LATE_FLASH_MEMBER void reset() {
    end_map = controls;
    checked_endpoint(end_map);
    arc = math::MobiusArc(end_map);
    seeded = true;
  }

  /** @brief Whether advance() or reset() has prepared an interval.
   * @return True once an interval exists. */
  bool active() const { return seeded; }

  /** @brief The committed frame-end map.
   * @return The controls snapshot of the last advance() or reset(). */
  const math::MobiusParams &end() const { return end_map; }

  /** @brief The frame's interval.
   * @return Geodesic from the previous committed endpoint to the current
   *         one, both projectively scaled, so sampled maps stay bounded; a
   *         seeded interval holds the committed map itself. */
  const math::MobiusArc &interval() const { return arc; }

  /// Bounds on the displacement of a plane-translation interval.
  struct TranslationBound {
    float shift; ///< Distance between endpoint offsets.
    float reach; ///< Largest offset magnitude over the interval.
  };

  /** @brief Bounds a prepared interval whose endpoints are plane translations.
   * @details The offset interpolates linearly between the endpoints.
   * @return Shift and reach in plane units. */
  HS_HOT_INLINE TranslationBound translation_bound() const {
    const math::Complex start_offset = math::mobius_translation(arc.from);
    const math::Complex end_offset = math::mobius_translation(end_map);
    return {(end_offset - start_offset).magnitude(),
            fmaxf(start_offset.magnitude(), end_offset.magnitude())};
  }

  /** @brief The map at a frame fraction.
   * @param t Frame fraction in [0, 1].
   * @return end() at @p t >= 1 or on a flat surface; else the interval at
   *         @p t. */
  HS_HOT_FLASH_MEMBER math::MobiusParams params_at(float t) const {
    HS_AUDIT_CHECK(seeded, "MobiusPlacement: no interval before advance()");
    if (t >= 1.0f || Spacetime::flat_surface())
      return end_map;
    return arc.sample(t);
  }

  /** @brief The map prepared for a frame fraction.
   * @param t Frame fraction in [0, 1].
   * @return params_at() with its inverse. */
  PlacedMobius at(float t) const { return PlacedMobius(params_at(t)); }

private:
  /** @brief Projectively scales an endpoint after checking it.
   * @param map Candidate endpoint.
   * @return @p map divided by its largest coefficient component. */
  HS_FLASH_MEMBER static math::MobiusParams
  checked_endpoint(const math::MobiusParams &map) {
    const float peak = PlacedMobius::peak_component(map);
    const bool finite = std::isfinite(peak) && peak > 0.0f;
    const float scale = finite ? 1.0f / peak : 0.0f;
    const math::MobiusParams scaled(map.a * scale, map.b * scale, map.c * scale,
                                    map.d * scale);
    const math::Complex det = scaled.a * scaled.d - scaled.b * scaled.c;
    HS_CHECK(finite && det.squared_magnitude() >=
                           MOBIUS_SINGULAR_EPS * MOBIUS_SINGULAR_EPS,
             "MobiusPlacement: endpoint must be finite and nonsingular");
    return scaled;
  }

  /** @brief Checks the prepared interval's generator. */
  void check_interval() const {
    const math::MobiusGenerator &g = arc.step;
    // no death case: checked endpoints scaled to unit peak give a finite step
    HS_CHECK(std::isfinite(g.alpha.re) && std::isfinite(g.alpha.im) &&
                 std::isfinite(g.beta.re) && std::isfinite(g.beta.im) &&
                 std::isfinite(g.gamma.re) && std::isfinite(g.gamma.im),
             "MobiusPlacement: interval generator must be finite");
  }

  const math::MobiusParams &controls;        ///< Live coefficients.
  math::MobiusParams end_map;                ///< Committed frame-end map.
  math::MobiusArc arc{math::MobiusParams()}; ///< Frame interval.
  bool seeded = false;                       ///< An interval exists.
};

/**
 * @brief Draw-scoped cache of a value prepared at a frame fraction.
 * @tparam Prepare Callable taking a frame fraction and returning the prepared
 *         value.
 * @details Holds the value of the most recent fraction, so a traversal that
 * samples many points at a few fractions prepares once per run of equal
 * fractions. The cache reads what @p Prepare borrows; it is valid until a
 * borrowed component's next advance().
 */
template <typename Prepare> class FractionCache {
public:
  /** @brief Prepares the frame-end value.
   * @param prepare Preparation at a frame fraction. */
  explicit FractionCache(Prepare prepare)
      : prepare(std::move(prepare)), value(this->prepare(1.0f)) {}

  /** @brief The value prepared at a frame fraction.
   * @param t Frame fraction in [0, 1].
   * @return The cached value when @p t equals the previous fraction, else
   *         a fresh preparation at @p t. */
  HS_HOT_INLINE const auto &at(float t) {
    if (t != fraction) {
      value = prepare(t);
      fraction = t;
    }
    return value;
  }

private:
  Prepare prepare;                              ///< Preparation.
  std::invoke_result_t<Prepare &, float> value; ///< Cached value.
  float fraction = 1.0f;                        ///< Fraction of value.
};

/**
 * @brief Component values prepared for one sampling time, in author order.
 * @tparam Maps Prepared component types, local side first.
 */
template <typename... Maps> struct PlacedChain {
  static constexpr bool RIGID = (Maps::RIGID && ...); ///< Every map rigid.
  std::tuple<Maps...> maps;                           ///< Prepared maps.

  /** @brief The display point a local point lands on.
   * @param local Unit local point.
   * @return @p local through every map, first map first. */
  math::Vector to_display(const math::Vector &local) const {
    return forward_from<0>(local);
  }

  /** @brief The local point that lands on a display point.
   * @param display Unit display point.
   * @return @p display back through every inverse, last map first. */
  math::Vector to_local(const math::Vector &display) const {
    return inverse_from<sizeof...(Maps)>(display);
  }

  /** @brief Forward angular length ratio at a local point.
   * @param local Unit local point.
   * @return Product of each map's stretch at its own input. */
  float stretch_at_local(const math::Vector &local) const {
    return stretch_from<0>(local);
  }

  /** @brief The composed rotation of a rigid chain.
   * @return Unit pose taking local points to display points. */
  math::Quaternion pose() const
    requires RIGID
  {
    return pose_from<0>(math::Quaternion());
  }

private:
  /** @brief Carries a point through map @p I and those after it.
   * @tparam I Map index.
   * @param p Point at map @p I's input.
   * @return The display point. */
  template <size_t I> math::Vector forward_from(const math::Vector &p) const {
    if constexpr (I == sizeof...(Maps))
      return p;
    else
      return forward_from<I + 1>(std::get<I>(maps).to_display(p));
  }
  /** @brief Carries a point back through the maps before index @p I.
   * @tparam I One past the last map applied.
   * @param d Point at map @p I - 1's output.
   * @return The local point. */
  template <size_t I> math::Vector inverse_from(const math::Vector &d) const {
    if constexpr (I == 0)
      return d;
    else
      return inverse_from<I - 1>(std::get<I - 1>(maps).to_local(d));
  }
  /** @brief Stretch of map @p I and those after it.
   * @tparam I Map index.
   * @param p Point at map @p I's input.
   * @return Product of the maps' stretches at their inputs. */
  template <size_t I> float stretch_from(const math::Vector &p) const {
    if constexpr (I == sizeof...(Maps)) {
      return 1.0f;
    } else {
      const auto &map = std::get<I>(maps);
      if constexpr (std::remove_cvref_t<decltype(map)>::RIGID)
        return stretch_from<I + 1>(map.to_display(p));
      else
        return map.stretch_at_local(p) * stretch_from<I + 1>(map.to_display(p));
    }
  }
  /** @brief Composes map @p I's pose and those after it onto a pose.
   * @tparam I Map index.
   * @param q Pose of the maps before @p I.
   * @return The composed pose. */
  template <size_t I>
  math::Quaternion pose_from(const math::Quaternion &q) const {
    if constexpr (I == sizeof...(Maps))
      return q;
    else
      return pose_from<I + 1>(std::get<I>(maps).pose * q);
  }
};

/**
 * @brief Ordered placement over persistent components, local side first.
 * @tparam Components Component types offering `at(float)` and `RIGID`.
 * @details Borrows the components, which the effect owns and advances.
 */
template <typename... Components> class Placement {
  /// Whether a component type owns an interval its owner advances.
  template <typename C>
  static constexpr bool OWNS_INTERVAL =
      requires(std::remove_cv_t<C> &component) { component.advance(); };

public:
  /// Every component is rigid.
  static constexpr bool RIGID = (std::remove_cv_t<Components>::RIGID && ...);
  /// No interval-owning component is borrowed const.
  static constexpr bool ADVANCEABLE =
      ((!OWNS_INTERVAL<Components> || !std::is_const_v<Components>) && ...);
  /// A non-rigid placement can move output between segment bands.
  static constexpr bool CROSSES_SEGMENTS = !RIGID;
  /// A non-rigid placement whose every component prepares a rotation or a
  /// Mobius map prepares their composition as one Mobius map.
  static constexpr bool FOLDS_TO_MOBIUS =
      !RIGID &&
      (requires(const Components &part) { part.at(0.0f).mobius(); } && ...);
  /// Values prepared for one sampling time.
  using AtTime = std::conditional_t<
      FOLDS_TO_MOBIUS, PlacedMobius,
      PlacedChain<decltype(std::declval<const Components &>().at(0.0f))...>>;

  /** @brief Borrows components in author order.
   * @param components Persistent components, local side first. */
  explicit Placement(Components &...components) : parts(components...) {}

  /** @brief The placement prepared for a frame fraction.
   * @param t Frame fraction in [0, 1].
   * @return Every component prepared at @p t, composed into one Mobius map
   *         when FOLDS_TO_MOBIUS. */
  AtTime at(float t) const {
    if constexpr (FOLDS_TO_MOBIUS) {
      math::MobiusParams map;
      std::apply(
          [&](const auto &...part) {
            ((map = math::mobius_compose(part.at(t).mobius(), map)), ...);
          },
          parts);
      return PlacedMobius(map);
    } else {
      return std::apply(
          [t](const auto &...part) { return AtTime{{part.at(t)...}}; }, parts);
    }
  }

  /** @brief Advances every component that owns an interval.
   * @details Unavailable while an interval-owning component is borrowed
   * const; its owner advances it. */
  void advance()
    requires ADVANCEABLE
  {
    std::apply(
        [](auto &...part) {
          (
              [&] {
                if constexpr (requires { part.advance(); })
                  part.advance();
              }(),
              ...);
        },
        parts);
  }

  /** @brief Seeds every component that owns an interval from its controls.
   * @details Unavailable while an interval-owning component is borrowed
   * const; its owner resets it. */
  void reset()
    requires ADVANCEABLE
  {
    std::apply(
        [](auto &...part) {
          (
              [&] {
                if constexpr (requires { part.reset(); })
                  part.reset();
              }(),
              ...);
        },
        parts);
  }

  /** @brief Angular bound on a rigid placement's frame motion.
   * @return Sum of the components' sweep arcs, radians. */
  float sweep_arc() const
    requires RIGID
  {
    return std::apply(
        [](const auto &...part) { return (0.0f + ... + part.sweep_arc()); },
        parts);
  }

private:
  std::tuple<Components &...> parts; ///< Borrowed components.
};

} // namespace Render
