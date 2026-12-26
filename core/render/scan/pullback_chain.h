/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <concepts>
#include <type_traits>
#include <utility>
#include "core/math/3dmath.h"
#include "core/memory.h"
#include "core/render/canvas.h"
#include "core/render/filter/pipeline.h"
#include "core/render/scan/column_basis.h"
#include "core/render/spacetime.h"
#include "core/render/spacetime/pose_table.h"

/**
 * @file pullback_chain.h
 * @brief Scans through world stages that move points: each pixel direction is
 * pulled back through the stages' inverses at its column's sweep time.
 */

namespace Scan {

/**
 * @brief Whether a world stage supplies the rigid poses a scan pulls pixel
 *        directions back through.
 * @tparam Stage World stage type.
 * @details `pose_history(copy, poses)` writes at most
 * Spacetime::POSE_HISTORY_CAP unit poses of copy `copy`, evenly spaced over
 * the frame and oldest first, and returns their count; the stage sends a point
 * `v` to `rotate(v, pose)` at the pose's time. An optional `copy_count()`
 * counts the copies, one without it. An optional `pose_admits(copy, v)` tells
 * whether the stage sends its input point `v` through copy `copy`.
 */
template <typename Stage>
concept PoseStage =
    requires(const Stage &stage, int copy, math::Quaternion *poses) {
      { stage.pose_history(copy, poses) } -> std::same_as<int>;
    };

/**
 * @brief Whether a world stage supplies a closed-form inverse a scan pulls
 *        pixel directions back through one pixel at a time.
 * @tparam Stage World stage type.
 * @details `pullback_at(canvas, t)` returns the stage prepared at frame
 * fraction `t`: its `to_local(v)` maps an output point to the input point the
 * stage sends there, and its `stretch_at_local(v)` is the factor by which the
 * stage stretches arcs at input point `v`.
 */
template <typename Stage>
concept MapStage =
    requires(Stage &stage, const Canvas &cv, float t, const math::Vector &v) {
      { stage.pullback_at(cv, t).to_local(v) } -> std::same_as<math::Vector>;
      { stage.pullback_at(cv, t).stretch_at_local(v) } -> std::same_as<float>;
    };

/// Largest product of map stages' stretch bounds under which a scan bounds
/// pulled-back pixels by the images of a shape's caps.
inline constexpr float MAPPED_CAP_STRETCH_LIMIT = 8.0f;

/// Slack in a cap image's cosine covering the float rounding of the image and
/// of each pixel's pullback within MAPPED_CAP_STRETCH_LIMIT.
inline constexpr float MAPPED_CAP_SLACK = 1e-3f;

namespace detail {
/** @brief The leading stage of a typed pipeline, when it runs in world space.
 * @tparam P Pipeline type. */
template <typename P> struct WorldHead {
  static constexpr bool WORLD = false; ///< No leading world stage.
};

/** @brief The leading stage of a non-empty typed pipeline.
 * @tparam W,H Canvas dimensions.
 * @tparam Head Leading stage.
 * @tparam Tail Remaining stages. */
template <int W, int H, typename Head, typename... Tail>
struct WorldHead<Pipeline<W, H, Head, Tail...>> {
  static constexpr bool WORLD = !Head::is_2d; ///< Head runs in world space.
  using Stage = Head;                         ///< Leading stage.
  using Next = Pipeline<W, H, Tail...>;       ///< Pipeline after it.
};

/** @brief The leading stage of a pipeline's prepared replacing-terminal frame.
 * @tparam W,H Canvas dimensions.
 * @tparam Head Leading stage.
 * @tparam Tail Remaining stages. */
template <int W, int H, typename Head, typename... Tail>
struct WorldHead<PreparedTerminalFrame<Pipeline<W, H, Head, Tail...>>> {
  static constexpr bool WORLD = !Head::is_2d; ///< Head runs in world space.
  using Stage = Head;                         ///< Leading stage.
  /// Prepared frame of the stages after it.
  using Next = PreparedTerminalFrame<Pipeline<W, H, Tail...>>;
};

/// Whether P is a replacing pipeline's prepared frame.
template <typename P> inline constexpr bool IS_PREPARED_FRAME = false;
/// Matches every prepared frame.
template <typename Owner>
inline constexpr bool IS_PREPARED_FRAME<PreparedTerminalFrame<Owner>> = true;

/** @brief Stage @p I of a typed pipeline.
 * @tparam P Pipeline type.
 * @tparam I Stage index. */
template <typename P, int I> struct StageAt {
  /// The stage type.
  using type = typename StageAt<typename WorldHead<P>::Next, I - 1>::type;
};

/** @brief The leading stage of a typed pipeline.
 * @tparam P Pipeline type. */
template <typename P> struct StageAt<P, 0> {
  using type = typename WorldHead<P>::Stage; ///< The stage type.
};

/// A world stage that leaves points unmoved.
inline constexpr int STAGE_IDENTITY = 0;
/// A world stage that moves points by rigid poses (Scan::PoseStage).
inline constexpr int STAGE_RIGID = 1;
/// A world stage with a per-pixel inverse (Scan::MapStage).
inline constexpr int STAGE_MAP = 2;
/// A moving world stage a scan cannot pull back through.
inline constexpr int STAGE_UNSUPPORTED = 3;

/** @brief How a scan pulls back through a world stage.
 * @tparam Stage World stage type. */
template <typename Stage>
inline constexpr int STAGE_KIND = [] {
  if constexpr (Stage::world_transform_is_identity)
    return STAGE_IDENTITY;
  else if constexpr (PoseStage<Stage>)
    return STAGE_RIGID;
  else if constexpr (MapStage<Stage>)
    return STAGE_MAP;
  else
    return STAGE_UNSUPPORTED;
}();

/** @brief Leading world stages up to and including the last that moves
 *         points.
 * @tparam P Pipeline type.
 * @return The count, 0 without a moving world stage. */
template <typename P> consteval int prefix_length() {
  using Head = WorldHead<P>;
  if constexpr (!Head::WORLD) {
    return 0;
  } else {
    constexpr int rest = prefix_length<typename Head::Next>();
    if constexpr (rest > 0)
      return rest + 1;
    else
      return Head::Stage::world_transform_is_identity ? 0 : 1;
  }
}

/** @brief Whether every stage of a prefix is of a kind a scan handles.
 * @tparam P Pipeline type.
 * @tparam I Stage indices.
 * @return True when no stage is unsupported. */
template <typename P, int... I>
consteval bool prefix_supported(std::integer_sequence<int, I...>) {
  return ((STAGE_KIND<typename StageAt<P, I>::type> != STAGE_UNSUPPORTED) &&
          ...);
}

/** @brief Whether a prefix holds a stage of a kind.
 * @tparam P Pipeline type.
 * @tparam KIND Stage kind.
 * @tparam I Stage indices.
 * @return True when some stage has kind KIND. */
template <typename P, int KIND, int... I>
consteval bool prefix_has(std::integer_sequence<int, I...>) {
  return ((STAGE_KIND<typename StageAt<P, I>::type> == KIND) || ...);
}

/** @brief Whether a prefix holds a stage selecting copies by position.
 * @tparam P Pipeline type.
 * @tparam I Stage indices.
 * @return True when some stage has pose_admits(). */
template <typename P, int... I>
consteval bool prefix_admits(std::integer_sequence<int, I...>) {
  return (requires(const typename StageAt<P, I>::type &stage,
                   const math::Vector &v) { stage.pose_admits(0, v); } ||
          ...);
}
} // namespace detail

/// Leading world stages of a pipeline a scan pulls pixel directions back
/// through: up to and including the last that moves points.
template <typename P>
inline constexpr int pullback_stage_count = detail::prefix_length<P>();

/**
 * @brief Whether a scan pulls pixel directions back through a pipeline's
 *        world stages.
 * @tparam P Pipeline type.
 * @details True for a typed pipeline, or a replacing pipeline's prepared
 * frame, with a world stage that moves points, whose world stages up to the
 * last such one each leave points unmoved, are a Scan::PoseStage, or are a
 * Scan::MapStage.
 */
template <typename P>
inline constexpr bool pulls_back_world = [] {
  if constexpr (pullback_stage_count<P> == 0)
    return false;
  else
    return detail::prefix_supported<P>(
        std::make_integer_sequence<int, pullback_stage_count<P>>{});
}();

/// Whether a pulled-back pipeline has a stage with a per-pixel inverse.
template <typename P>
inline constexpr bool pulls_back_per_pixel =
    pulls_back_world<P> &&
    detail::prefix_has<P, detail::STAGE_MAP>(
        std::make_integer_sequence<int, pullback_stage_count<P>>{});

/// Whether a pulled-back pipeline's plots must recover each stage's input
/// point: some stage selects copies by position or leaves points unmoved.
template <typename P>
inline constexpr bool pulls_back_inputs =
    detail::prefix_has<P, detail::STAGE_IDENTITY>(
        std::make_integer_sequence<int, pullback_stage_count<P>>{}) ||
    detail::prefix_admits<P>(
        std::make_integer_sequence<int, pullback_stage_count<P>>{});

/**
 * @brief The stage a pipeline applies first.
 * @param pipeline Typed pipeline, or a replacing pipeline's prepared frame.
 * @return Its leading stage.
 */
template <typename P> auto &head_of(P &pipeline) { return pipeline.head(); }

/**
 * @brief The stages after a pipeline's first.
 * @param pipeline Typed pipeline, or a replacing pipeline's prepared frame.
 * @return The rest of the pipeline, or of the prepared frame.
 */
template <typename P> auto &next_of(P &pipeline) {
  if constexpr (detail::IS_PREPARED_FRAME<P>)
    return pipeline.next_frame();
  else
    return pipeline.next;
}

/**
 * @brief Stage @p I of a pipeline.
 * @tparam I Stage index.
 * @param pipeline Typed pipeline.
 * @return The stage.
 */
template <int I, typename P> auto &stage_at(P &pipeline) {
  if constexpr (I == 0)
    return head_of(pipeline);
  else
    return stage_at<I - 1>(next_of(pipeline));
}

/**
 * @brief The stages from index @p I on.
 * @tparam I Stage index.
 * @param pipeline Typed pipeline.
 * @return The pipeline suffix.
 */
template <int I, typename P> auto &suffix_at(P &pipeline) {
  if constexpr (I == 0)
    return pipeline;
  else
    return suffix_at<I - 1>(next_of(pipeline));
}

/**
 * @brief The stages after the world stages a scan pulls back through.
 * @param pipeline Typed pipeline satisfying Scan::pulls_back_world.
 * @return The suffix, whose stages leave world points unmoved.
 */
template <typename P> auto &unmoved_tail(P &pipeline) {
  return suffix_at<pullback_stage_count<P>>(pipeline);
}

/**
 * @brief A direction turned by the rotation the canvas's column-time state
 *        gives a column.
 * @tparam W,H Canvas dimensions.
 * @param time Column-time state with a rotated basis.
 * @param c First-arm column.
 * @param v Direction to turn.
 * @return @p v carried from the fixed meridian's frame to the column's entry
 *         frame.
 */
template <int W, int H>
HS_HOT_INLINE math::Vector turn_by_column(const ColumnBasis &time, int c,
                                          const math::Vector &v) {
  const math::Vector e(math::TrigLUT<W, H>::cos_theta_data()[c], 0.0f,
                       math::TrigLUT<W, H>::sin_theta[c]);
  const math::Vector t = math::cross(e, math::Vector(0.0f, 1.0f, 0.0f));
  const math::Vector &a = time.azimuth[c];
  const math::Vector &u = time.up[c];
  return a * math::dot(v, e) + u * v.y + math::cross(a, u) * math::dot(v, t);
}

/**
 * @brief Row band a shape's colatitude band about its Y axis covers once that
 *        axis is turned onto another.
 * @tparam H Canvas height in rows.
 * @param axis Unit direction the shape's Y axis is turned onto.
 * @param phi_lo Least colatitude of the shape about its Y axis (radians).
 * @param phi_hi Greatest colatitude of the shape about its Y axis (radians).
 * @return Rows covering every point within the band about @p axis.
 * @details A point `phi` from @p axis, which lies `alpha` from the Y axis,
 * lies between `|phi - alpha|` and `min(phi + alpha, 2 PI - phi - alpha)` from
 * the Y axis.
 */
template <int H>
inline SDF::Bounds turned_band_rows(const math::Vector &axis, float phi_lo,
                                    float phi_hi) {
  const float alpha = acosf(hs::clamp(axis.y, -1.0f, 1.0f));
  const auto farthest = [&](float phi) {
    return fminf(phi + alpha, 2.0f * math::PI_F - phi - alpha);
  };
  const float lo = phi_lo <= alpha && alpha <= phi_hi
                       ? 0.0f
                       : fminf(fabsf(phi_lo - alpha), fabsf(phi_hi - alpha));
  const float turned = math::PI_F - alpha;
  const float hi = phi_lo <= turned && turned <= phi_hi
                       ? math::PI_F
                       : fmaxf(farthest(phi_lo), farthest(phi_hi));
  return SDF::phi_bounds_to_rows<H>(lo, hi);
}

/**
 * @brief One copy of a pipeline's pulled-back world stages: each stage's
 *        inverse at every column's sweep time.
 * @tparam W Canvas width in columns.
 * @tparam H Canvas height in rows.
 * @tparam P Typed pipeline satisfying Scan::pulls_back_world.
 * @details Column `c`, lit at fraction `u`, carries a screen direction back
 * through the stages from last to first, each at `u`; with temporal sampling
 * disabled every stage stands at its endpoint. A chain lives in a scratch
 * arena for one draw.
 */
template <int W, int H, typename P> class PullbackChain {
public:
  static constexpr int L = pullback_stage_count<P>; ///< Pulled-back stages.
  static constexpr int HALF = W / 2; ///< Distinct sweep fractions.

  /** @brief Each stage's input point for one pixel. */
  struct Inputs {
    math::Vector at[L]; ///< Input point of each stage.
    float stretch;      ///< Product of the stages' stretches.
  };

  /**
   * @brief Allocates the per-column inverses, none filled.
   * @param pipeline Pipeline whose stages the chain inverts; must outlive it.
   * @param arena Scratch arena receiving the entries.
   */
  HS_FLASH_MEMBER PullbackChain(P &pipeline, Arena &arena)
      : pipeline(pipeline) {
    allocate<0>(arena);
    if constexpr (!pulls_back_per_pixel<P>) {
      azimuth = arena.allocate_n<math::Vector>(HALF);
      up = arena.allocate_n<math::Vector>(HALF);
    }
  }

  PullbackChain(P &&, Arena &) = delete;

  /** @brief Copies of the stages, flattened with the first stage's copy
   *         varying fastest.
   * @return The product of the stages' copy counts. */
  int copies() { return copies_from<0>(); }

  /**
   * @brief Fills every stage's inverses for one copy.
   * @param canvas Canvas identifying the frame.
   * @param copy Flattened copy index in [0, copies()).
   */
  HS_FLASH_MEMBER void select(const Canvas &canvas, int copy) {
    flat = Spacetime::flat_surface();
    arc = 0.0f;
    rate = 0.0f;
    fill<0>(canvas, copy);
  }

  /**
   * @brief Carries a screen direction back through every stage.
   * @param q Unit screen direction at the fixed meridian.
   * @param c First-arm column whose sweep time the stages stand at.
   * @param in Receives each stage's input point and the stages' stretch.
   */
  HS_HOT_INLINE void pull_back(const math::Vector &q, int c, Inputs &in) {
    in.stretch = 1.0f;
    math::Vector p = q;
    pull_from<L - 1>(p, c, in);
  }

  /**
   * @brief Whether every position-selecting stage sends its input through the
   *        selected copy.
   * @param in Stage inputs from pull_back().
   * @return The stages' joint verdict.
   */
  HS_HOT_INLINE bool admits(const Inputs &in) { return admits_from<0>(in); }

  /**
   * @brief Runs the stages that leave points unmoved over a sample's
   *        registers, first stage first.
   * @param canvas Canvas identifying the frame.
   * @param in Stage inputs from pull_back().
   * @param color Sample color, updated in place.
   * @param age Sample age, updated in place.
   * @param alpha Sample opacity, updated in place.
   * @param t Frame fraction of the sample's column.
   * @return False when a stage drops the sample.
   */
  HS_HOT_INLINE bool shade(Canvas &canvas, const Inputs &in, Pixel &color,
                           float &age, float &alpha, float t) {
    return shade_from<0>(canvas, in, color, age, alpha, t);
  }

  /**
   * @brief Folds the rigid stages of the selected copy into a per-column
   *        basis.
   * @param time The canvas's column-time state, or null.
   * @param bound_rotation Whether the state's sweep arc bounds each entry's
   *        rotation from the fixed meridian, as a scan bounding the shape
   *        where it stands at the current endpoint reads it; otherwise it
   *        bounds the stages' and the state's motion over the frame.
   * @param axis Receives the direction the stages turn the Y axis onto at the
   *        current endpoint.
   * @return Column-time state over the chain's entries, carrying @p time's
   *         birth, mesh pass and, with its rotated basis, drift.
   * @details Column `c` evaluates along `D(u) * R(u)^-1` applied to its
   * fixed-meridian direction: `R(u)` composes the stages at `u`, and `D(u)`
   * is the rotation @p time gives the column, identity without one.
   */
  HS_FLASH_MEMBER ColumnBasis fold(const ColumnBasis *time, bool bound_rotation,
                                   math::Vector &axis) {
    static_assert(!pulls_back_per_pixel<P>,
                  "a per-pixel inverse does not fold into a column basis");
    math::TrigLUT<W, H>::ensure();
    const float *cos_theta = math::TrigLUT<W, H>::cos_theta_data();
    const float *sin_theta = math::TrigLUT<W, H>::sin_theta.data();
    const bool turned = time && time->azimuth;
    float max_chord_sq = 0.0f;
    float min_sine_sq = 1.0f;
    for (int c = 0; c < HALF; ++c) {
      const math::Vector e(cos_theta[c], 0.0f, sin_theta[c]);
      const math::Vector y(0.0f, 1.0f, 0.0f);
      Inputs a, b;
      pull_back(e, c, a);
      pull_back(y, c, b);
      azimuth[c] = turned ? turn_by_column<W, H>(*time, c, a.at[0]) : a.at[0];
      up[c] = turned ? turn_by_column<W, H>(*time, c, b.at[0]) : b.at[0];
      if (bound_rotation) {
        const math::Vector t = math::cross(e, y);
        const math::Vector tangent = math::cross(azimuth[c], up[c]);
        const math::Vector da = azimuth[c] - e;
        const math::Vector du = up[c] - y;
        const math::Vector dt = tangent - t;
        // The squared frame chord is 8 sin^2(angle / 2).
        const float chord_sq =
            math::dot(da, da) + math::dot(du, du) + math::dot(dt, dt);
        if (chord_sq > 7.98f) {
          // Near a half turn the skew still resolves 2 sin(angle).
          const auto skew = math::cross(e, azimuth[c]) + math::cross(y, up[c]) +
                            math::cross(t, tangent);
          min_sine_sq = fminf(min_sine_sq, 0.25f * math::dot(skew, skew));
        } else {
          max_chord_sq = fmaxf(max_chord_sq, chord_sq);
        }
      }
    }
    ColumnBasis view;
    if (time) {
      view = *time;
      if (!turned) {
        view.drift = math::Vector(0.0f, 0.0f, 0.0f);
        view.sweep_arc = 0.0f;
        view.sweep_rate = 0.0f;
      }
    }
    view.azimuth = azimuth;
    view.up = up;
    if (bound_rotation) {
      const float largest = min_sine_sq < 1.0f
                                ? math::PI_F - asinf(sqrtf(min_sine_sq))
                                : 2.0f * asinf(sqrtf(0.125f * max_chord_sq));
      view.sweep_arc = largest + ColumnBasisTable<W, H>::SWEEP_PAD;
    } else {
      view.sweep_arc += arc;
    }
    view.sweep_rate += rate;
    if (time && (view.sweep_arc != time->sweep_arc ||
                 view.sweep_rate != time->sweep_rate)) {
      view.mesh.face_pads = nullptr;
      view.mesh.compact_face_pads = nullptr;
      view.mesh.wide_face_pads = nullptr;
    }
    axis = endpoint_axis<0>(math::Vector(0.0f, 1.0f, 0.0f));
    return view;
  }

  /**
   * @brief The cap the selected copy's stages send a cap onto at a column's
   *        sweep time.
   * @param c First-arm column.
   * @param cap Cap at the first stage's input, its cosine in (-1, 1);
   *        receives its image at the last stage's output.
   * @return False when a stage cannot map caps, the image is not finite, or
   *         the map stages' stretch bounds multiply past
   *         MAPPED_CAP_STRETCH_LIMIT.
   */
  HS_HOT_INLINE bool display_cap(int c, math::SphericalCap &cap) const {
    float stretch = 1.0f;
    return cap_from<0>(c, cap, stretch) &&
           stretch <= MAPPED_CAP_STRETCH_LIMIT && std::isfinite(cap.cosine) &&
           std::isfinite(cap.axis.x) && std::isfinite(cap.axis.y) &&
           std::isfinite(cap.axis.z);
  }

  /**
   * @brief The rigid stages' composed inverse at a column.
   * @param c First-arm column.
   * @return The rotation carrying a screen direction back to the first
   *         stage's input at the column's sweep time.
   */
  math::Quaternion inverse_at(int c) {
    static_assert(!pulls_back_per_pixel<P>,
                  "a per-pixel inverse is not a rotation");
    return inverse_from<0>(c);
  }

private:
  template <int S> using Stage = typename detail::StageAt<P, S>::type;
  template <int S> static constexpr int KIND = detail::STAGE_KIND<Stage<S>>;
  template <int S>
  using MapInverse = decltype(std::declval<Stage<S> &>().pullback_at(
      std::declval<const Canvas &>(), 0.0f));

  /** @brief Allocates stage @p S's inverses and those after it.
   * @tparam S Stage index.
   * @param arena Scratch arena. */
  template <int S> void allocate(Arena &arena) {
    if constexpr (KIND<S> == detail::STAGE_RIGID)
      columns[S] = arena.allocate_n<math::Quaternion>(HALF);
    else if constexpr (KIND<S> == detail::STAGE_MAP)
      columns[S] = arena.allocate_n<MapInverse<S>>(HALF);
    else
      columns[S] = nullptr;
    if constexpr (S + 1 < L)
      allocate<S + 1>(arena);
  }

  /** @brief Copy count of stage @p S and those after it.
   * @tparam S Stage index.
   * @return The product. */
  template <int S> int copies_from() {
    int count = 1;
    if constexpr (KIND<S> == detail::STAGE_RIGID)
      count = stage_copy_count(stage_at<S>(pipeline));
    if constexpr (S + 1 < L)
      return Filter::copy_count_product(count, copies_from<S + 1>());
    else
      return count;
  }

  /** @brief Copy count of a stage.
   * @tparam StageT Stage type.
   * @param stage The stage.
   * @return `stage.copy_count()`, or 1 without one. */
  template <typename StageT> static int stage_copy_count(StageT &stage) {
    if constexpr (requires { stage.copy_count(); })
      return stage.copy_count();
    else
      return 1;
  }

  /** @brief Fills stage @p S's inverses and those after it for a copy.
   * @tparam S Stage index.
   * @param canvas Canvas identifying the frame.
   * @param copy Flattened copy index of stage @p S onward. */
  template <int S> void fill(const Canvas &canvas, int copy) {
    auto &stage = stage_at<S>(pipeline);
    int rest = copy;
    if constexpr (KIND<S> == detail::STAGE_RIGID) {
      const int count = stage_copy_count(stage);
      selected[S] = copy % count;
      rest = copy / count;
      int n = stage.pose_history(selected[S], history);
      // no death case: every engine PoseStage reports a fixed count in range
      HS_CHECK(n >= 1 && n <= Spacetime::POSE_HISTORY_CAP,
               "PoseStage: pose count out of range");
      const math::Quaternion *poses = history;
      if (flat) {
        poses += n - 1;
        n = 1;
      }
      last[S] = poses[n - 1];
      auto *inverse = static_cast<math::Quaternion *>(columns[S]);
      Spacetime::for_each_time_pose(poses, n, W,
                                    [&](int c, const math::Quaternion &pose) {
                                      inverse[c] = pose.conjugate();
                                    });
      if (n > 1) {
        const Spacetime::HistoryTurn turn = Spacetime::history_turn(poses, n);
        arc += turn.arc + ColumnBasisTable<W, H>::SWEEP_PAD;
        rate += turn.rate + ColumnBasisTable<W, H>::SWEEP_PAD;
      }
    } else if constexpr (KIND<S> == detail::STAGE_MAP) {
      auto *inverse = static_cast<MapInverse<S> *>(columns[S]);
      for (int c = 0; c < HALF; ++c)
        ::new (static_cast<void *>(inverse + c))
            MapInverse<S>(stage.pullback_at(
                canvas, flat ? 1.0f : Spacetime::SamplingSurface<W>::time(c)));
    }
    if constexpr (S + 1 < L)
      fill<S + 1>(canvas, rest);
  }

  /** @brief Carries a point back through stage @p S and those before it.
   * @tparam S Stage index.
   * @param p Point at stage @p S's output, updated to the first input.
   * @param c First-arm column.
   * @param in Receives each stage's input. */
  template <int S>
  HS_HOT_INLINE void pull_from(math::Vector &p, int c, Inputs &in) {
    if constexpr (KIND<S> == detail::STAGE_RIGID) {
      p = math::rotate(p, static_cast<const math::Quaternion *>(columns[S])[c]);
    } else if constexpr (KIND<S> == detail::STAGE_MAP) {
      const auto &inverse = static_cast<const MapInverse<S> *>(columns[S])[c];
      p = inverse.to_local(p);
      in.stretch *= inverse.stretch_at_local(p);
    }
    in.at[S] = p;
    if constexpr (S > 0)
      pull_from<S - 1>(p, c, in);
  }

  /** @brief Carries a cap forward through stage @p S and those after it.
   * @tparam S Stage index.
   * @param c First-arm column.
   * @param cap Cap at stage @p S's input, updated to the last output.
   * @param stretch Product of the map stages' stretch bounds, updated.
   * @return False when a stage cannot map caps. */
  template <int S>
  HS_HOT_INLINE bool cap_from(int c, math::SphericalCap &cap,
                              float &stretch) const {
    if constexpr (KIND<S> == detail::STAGE_RIGID) {
      cap.axis = math::rotate(
          cap.axis,
          static_cast<const math::Quaternion *>(columns[S])[c].conjugate());
    } else if constexpr (KIND<S> == detail::STAGE_MAP) {
      const auto &inverse = static_cast<const MapInverse<S> *>(columns[S])[c];
      if constexpr (requires {
                      {
                        inverse.to_display(cap)
                      } -> std::same_as<math::SphericalCap>;
                      { inverse.stretch_bound() } -> std::same_as<float>;
                    }) {
        stretch *= inverse.stretch_bound();
        cap = inverse.to_display(cap);
      } else {
        return false;
      }
    }
    if constexpr (S + 1 < L)
      return cap_from<S + 1>(c, cap, stretch);
    else
      return true;
  }

  /** @brief Joint verdict of stage @p S and those after it.
   * @tparam S Stage index.
   * @param in Stage inputs.
   * @return Whether each position-selecting stage admits its input. */
  template <int S> HS_HOT_INLINE bool admits_from(const Inputs &in) {
    bool admitted = true;
    if constexpr (requires(Stage<S> &stage, const math::Vector &v) {
                    stage.pose_admits(0, v);
                  })
      admitted = stage_at<S>(pipeline).pose_admits(selected[S], in.at[S]);
    if constexpr (S + 1 < L)
      return admitted && admits_from<S + 1>(in);
    else
      return admitted;
  }

  /** @brief Runs stage @p S, when it leaves points unmoved, and those after.
   * @tparam S Stage index.
   * @param canvas Canvas identifying the frame.
   * @param in Stage inputs.
   * @param color,age,alpha Sample registers, updated in place.
   * @param t Frame fraction.
   * @return False when a stage drops the sample. */
  template <int S>
  HS_HOT_INLINE bool shade_from(Canvas &canvas, const Inputs &in, Pixel &color,
                                float &age, float &alpha, float t) {
    if constexpr (KIND<S> == detail::STAGE_IDENTITY) {
      bool passed = false;
      const auto capture = [&](const math::Vector &, const Pixel &c, float a,
                               float o) {
        color = c;
        age = a;
        alpha = o;
        passed = true;
      };
      auto &stage = stage_at<S>(pipeline);
      if constexpr (requires {
                      stage.plot_at(canvas, in.at[S], color, age, alpha, t,
                                    capture);
                    })
        stage.plot_at(canvas, in.at[S], color, age, alpha, t, capture);
      else
        stage.plot(in.at[S], color, age, alpha, capture);
      if (!passed)
        return false;
    }
    if constexpr (S + 1 < L)
      return shade_from<S + 1>(canvas, in, color, age, alpha, t);
    else
      return true;
  }

  /** @brief Turns a direction by the endpoint poses of stage @p S onward.
   * @tparam S Stage index.
   * @param v Direction at stage @p S's input.
   * @return The direction at the last stage's output. */
  template <int S> math::Vector endpoint_axis(const math::Vector &v) const {
    math::Vector out = v;
    if constexpr (KIND<S> == detail::STAGE_RIGID)
      out = math::rotate(v, last[S]);
    if constexpr (S + 1 < L)
      return endpoint_axis<S + 1>(out);
    else
      return out;
  }

  /** @brief Composed inverse of stage @p S onward at a column.
   * @tparam S Stage index.
   * @param c First-arm column.
   * @return The rotation from the last stage's output to stage @p S's
   *         input. */
  template <int S> math::Quaternion inverse_from(int c) const {
    math::Quaternion own;
    if constexpr (KIND<S> == detail::STAGE_RIGID)
      own = static_cast<const math::Quaternion *>(columns[S])[c];
    if constexpr (S + 1 < L)
      return own * inverse_from<S + 1>(c);
    else
      return own;
  }

  P &pipeline;              ///< Pipeline whose stages are inverted.
  void *columns[L];         ///< Each stage's per-column inverses, or null.
  int selected[L] = {};     ///< Copy each stage stands at.
  math::Quaternion last[L]; ///< Each rigid stage's endpoint pose.
  math::Quaternion history[Spacetime::POSE_HISTORY_CAP]; ///< Pose scratch.
  math::Vector *azimuth = nullptr; ///< Folded first-arm azimuths.
  math::Vector *up = nullptr;      ///< Folded up directions.
  float arc = 0.0f;                ///< Bound on the stages' frame motion.
  float rate = 0.0f; ///< Bound on the stages' turn per frame fraction.
  bool flat = false; ///< Whether every stage stands at its endpoint.
};

/**
 * @brief A plotting sink that recovers each pixel's input point at every
 *        pulled-back stage, drops what a position-selecting stage does not
 *        send through the copy, runs the stages that leave points unmoved,
 *        and plots into the stages after the pulled-back ones.
 * @tparam W,H Canvas dimensions.
 * @tparam Chain Scan::PullbackChain type.
 * @tparam Tail Stages after the pulled-back ones.
 */
template <int W, int H, typename Chain, typename Tail> struct PulledBackSink {
  Chain &chain; ///< Inverses of the selected copy.
  Tail &tail;   ///< Stages after the pulled-back ones.

  /**
   * @brief Plots one pixel.
   * @param cv Target canvas.
   * @param x Column.
   * @param y Row.
   * @param c Source color.
   * @param age Sample age.
   * @param alpha Sample opacity.
   */
  HS_HOT_INLINE void plot(Canvas &cv, int x, int y, const Pixel &c, float age,
                          float alpha) {
    const float s = math::TrigLUT<W, H>::sin_phi[y];
    const math::Vector q(s * math::TrigLUT<W, H>::cos_theta_data()[x],
                         math::TrigLUT<W, H>::cos_phi[y],
                         s * math::TrigLUT<W, H>::sin_theta[x]);
    emit(
        cv, x, q,
        [&](const Pixel &color, float a, float o) {
          tail.plot(cv, x, y, color, a, o);
        },
        c, age, alpha);
  }

  /**
   * @brief Plots at pixel coordinates.
   * @param cv Target canvas.
   * @param x Column coordinate.
   * @param y Row coordinate.
   * @param c Source color.
   * @param age Sample age.
   * @param alpha Sample opacity.
   */
  void plot(Canvas &cv, float x, float y, const Pixel &c, float age,
            float alpha) {
    const int column = math::wrap(static_cast<int>(lroundf(x)), W);
    emit(
        cv, column, math::pixel_to_vector<W, H>(x, y),
        [&](const Pixel &color, float a, float o) {
          tail.plot(cv, x, y, color, a, o);
        },
        c, age, alpha);
  }

  /**
   * @brief Plots at a screen direction.
   * @param cv Target canvas.
   * @param v Unit screen direction.
   * @param c Source color.
   * @param age Sample age.
   * @param alpha Sample opacity.
   */
  void plot(Canvas &cv, const math::Vector &v, const Pixel &c, float age,
            float alpha) {
    const math::PixelCoords p = math::vector_to_pixel<W, H>(v);
    plot(cv, p.x, p.y, c, age, alpha);
  }

private:
  /** @brief Runs the stage inputs of a pixel and emits what survives.
   * @param cv Target canvas.
   * @param x Column.
   * @param q Screen direction.
   * @param out Callable `(Pixel, age, alpha)` plotting the survivor.
   * @param c,age,alpha Sample registers. */
  template <typename OutFn>
  HS_HOT_INLINE void emit(Canvas &cv, int x, const math::Vector &q, OutFn &&out,
                          const Pixel &c, float age, float alpha) {
    typename Chain::Inputs in;
    chain.pull_back(q, Spacetime::SamplingSurface<W>::index(x), in);
    if (!chain.admits(in))
      return;
    Pixel color = c;
    const float t = Spacetime::column_time<W>(x);
    if (chain.shade(cv, in, color, age, alpha, t))
      out(color, age, alpha);
  }
};

/**
 * @brief A plotting sink for one pixel whose stage inputs are already
 *        recovered: runs the stages that leave points unmoved and plots into
 *        the stages after the pulled-back ones.
 * @tparam W Canvas width in columns.
 * @tparam Chain Scan::PullbackChain type.
 * @tparam Tail Stages after the pulled-back ones.
 */
template <int W, typename Chain, typename Tail> struct PulledBackPixel {
  Chain &chain;                     ///< Inverses of the selected copy.
  Tail &tail;                       ///< Stages after the pulled-back ones.
  const typename Chain::Inputs &in; ///< The pixel's stage inputs.

  /**
   * @brief Plots the pixel.
   * @param cv Target canvas.
   * @param x Column.
   * @param y Row.
   * @param c Source color.
   * @param age Sample age.
   * @param alpha Sample opacity.
   */
  HS_HOT_INLINE void plot(Canvas &cv, int x, int y, const Pixel &c, float age,
                          float alpha) {
    Pixel color = c;
    const float t = Spacetime::column_time<W>(x);
    if (chain.shade(cv, in, color, age, alpha, t))
      tail.plot(cv, x, y, color, age, alpha);
  }
};

/**
 * @brief Shape evaluated along pulled-back directions in a screen row band.
 * @tparam Shape Scanned shape.
 * @details Every row of the band is scanned whole.
 */
template <typename Shape> struct PulledBackShape {
  static constexpr bool is_solid = Shape::is_solid; ///< Solidity of Shape.
  /// Whether Shape decides solidity per sample.
  static constexpr bool MIXED_SOLIDITY = SDF::mixed_solidity<Shape>;

  const Shape &shape; ///< Scanned shape.
  SDF::Bounds band;   ///< Screen rows the copy can reach.

  /** @brief Screen rows the copy can reach.
   * @tparam H Canvas height in rows.
   * @return The band. */
  template <int H> SDF::Bounds get_vertical_bounds() const { return band; }

  /** @brief Requests a whole-row scan.
   * @tparam W,H Canvas dimensions.
   * @tparam OutFn Span sink type; receives nothing.
   * @return false. */
  template <int W, int H, typename OutFn>
  bool get_horizontal_intervals(int, OutFn &&) const {
    return false;
  }

  /**
   * @brief Distance at a pulled-back direction.
   * @tparam ComputeUVs Whether to compute shader registers.
   * @param p Pulled-back unit direction.
   * @param res Receives the shape's distance.
   */
  template <bool ComputeUVs>
  void distance(const math::Vector &p, SDF::DistanceResult &res) const {
    shape.template distance<ComputeUVs>(p, res);
  }

  /**
   * @brief Distance and deciding solidity at a pulled-back direction.
   * @tparam ComputeUVs Whether to compute shader registers.
   * @tparam Cover Coverage callable, as SDF::distance_solidity() takes it.
   * @param p Pulled-back unit direction.
   * @param res Receives the shape's distance.
   * @param cover Coverage of a report.
   * @return Whether @p res takes the solid AA path.
   */
  template <bool ComputeUVs, typename Cover>
  bool distance_mixed(const math::Vector &p, SDF::DistanceResult &res,
                      const Cover &cover) const {
    return shape.template distance_mixed<ComputeUVs>(p, res, cover);
  }
};

/**
 * @brief A shape whose distances are scaled to screen arcs by a map's local
 *        stretch.
 * @tparam Shape Scanned shape.
 */
template <typename Shape> struct StretchedShape {
  static constexpr bool is_solid = Shape::is_solid; ///< Solidity of Shape.
  /// Whether Shape decides solidity per sample.
  static constexpr bool MIXED_SOLIDITY = SDF::mixed_solidity<Shape>;

  const Shape &shape; ///< Scanned shape.
  float stretch;      ///< Screen arc per shape-space arc at the query.

  /**
   * @brief Distance at a pulled-back direction, in screen arcs.
   * @tparam ComputeUVs Whether to compute shader registers.
   * @param p Pulled-back unit direction.
   * @param res Receives the stretched distance and stroke half-width.
   *        Solid reference size, the far sentinel and `raw_dist` stay as
   *        reported, in shape-space arcs.
   */
  template <bool ComputeUVs>
  void distance(const math::Vector &p, SDF::DistanceResult &res) const {
    shape.template distance<ComputeUVs>(p, res);
    scale(res, !is_solid);
  }

  /**
   * @brief Distance in screen arcs and deciding solidity at a pulled-back
   *        direction.
   * @tparam ComputeUVs Whether to compute shader registers.
   * @tparam Cover Coverage callable, as SDF::distance_solidity() takes it.
   * @param p Pulled-back unit direction.
   * @param res Receives the stretched distance and stroke half-width.
   *        Solid reference size stays in shape space.
   * @param cover Coverage of a report in screen arcs.
   * @return Whether @p res takes the solid AA path.
   */
  template <bool ComputeUVs, typename Cover>
  bool distance_mixed(const math::Vector &p, SDF::DistanceResult &res,
                      const Cover &cover) const {
    const auto scaled_cover = [&](const SDF::DistanceResult &r, bool solid) {
      SDF::DistanceResult screen = r;
      scale(screen, true);
      return cover(screen, solid);
    };
    const bool solid =
        shape.template distance_mixed<ComputeUVs>(p, res, scaled_cover);
    scale(res, !solid);
    return solid;
  }

private:
  /** @brief Scales a report to screen arcs.
   * @param res Report scaled in place; a far sentinel stays as reported.
   * @param scale_size Whether to scale the reference size. */
  void scale(SDF::DistanceResult &res, bool scale_size) const {
    if (res.dist < SDF::FAR_SENTINEL)
      res.dist *= stretch;
    if (scale_size)
      res.size *= stretch;
  }
};

/**
 * @brief Runs a draw once per copy of a pipeline's pulled-back rigid world
 *        stages, each under a column basis folding the copy's inverses into
 *        the canvas's column-time state.
 * @tparam W,H Canvas dimensions.
 * @tparam P Typed pipeline satisfying Scan::pulls_back_world.
 * @tparam DrawFn Callable `(ScanRef &, PullbackChain<W, H, P> &)`.
 * @param pipeline Pipeline whose leading world stages move the drawn points.
 * @param canvas Destination canvas.
 * @param draw Draw through the stages after the pulled-back ones, scanning
 *        under the installed basis.
 * @details The installed basis's sweep arc bounds each entry's rotation, so a
 * scan bounding the shape where it stands at the current endpoint covers it.
 * Copies composite as the stages' forward plots do, one after another.
 */
template <int W, int H, typename P, typename DrawFn>
HS_FLASH_MEMBER void for_each_pulled_copy(P &pipeline, Canvas &canvas,
                                          DrawFn &&draw) {
  static_assert(!pulls_back_per_pixel<P>,
                "a per-pixel inverse does not fold into a column basis; "
                "draw through Scan::for_each_mapped_copy");
  using Chain = PullbackChain<W, H, P>;
  auto &tail = unmoved_tail(pipeline);
  const ColumnBasis *time = canvas.column_basis();
  ScratchScope scope(scratch_arena_b);
  Chain &chain = *scratch_arena_b.make<Chain>(pipeline, scratch_arena_b);
  const int copies = chain.copies();
  for (int copy = 0; copy < copies; ++copy) {
    chain.select(canvas, copy);
    math::Vector axis;
    const ColumnBasis view = chain.fold(time, true, axis);
    ColumnBasisScope installed(canvas, view);
    if constexpr (pulls_back_inputs<P>) {
      PulledBackSink<W, H, Chain, std::remove_reference_t<decltype(tail)>> sink{
          chain, tail};
      ScanRef ref(sink);
      draw(ref, chain);
    } else {
      ScanRef ref(tail);
      draw(ref, chain);
    }
  }
}

/**
 * @brief Pulls pixel directions back through one copy of a pipeline's world
 *        stages, one of them with a per-pixel inverse, and through the
 *        rotation and drift a column-time state gives each column.
 * @tparam W,H Canvas dimensions.
 * @tparam Chain Scan::PullbackChain type, its copy selected.
 * @details A pixel of first-arm column `c` is carried back through the stages
 * at the column's sweep time, then turned as Scan::PullbackChain::fold()
 * turns a rigid chain's entries: by the rotation the state gives the column,
 * and by its drift over the rest of the frame.
 */
template <int W, int H, typename Chain> class MappedPixels {
public:
  /**
   * @brief Binds a chain and a column-time state.
   * @param chain Inverses of the selected copy; must outlive this.
   * @param state Column-time state whose birth applies, and whose rotation
   *        and drift apply with its rotated basis; or null.
   */
  MappedPixels(Chain &chain, const ColumnBasis *state)
      : chain(chain), time(state && state->azimuth ? state : nullptr),
        birth(state && state->birth > 0.0f
                  ? Spacetime::SamplingSurface<W>::first_column_at(state->birth)
                  : 0),
        drift(time ? state->drift : math::Vector(0.0f, 0.0f, 0.0f)),
        drifting(math::dot(drift, drift) > 0.0f) {}

  /**
   * @brief Carries a screen direction back to the drawn shape's space.
   * @param c First-arm column whose sweep time the stages stand at.
   * @param q Unit screen direction.
   * @return The direction at the first stage's input, turned by the column's
   *         rotation and drift; stretch() and sink() read its stage inputs.
   */
  HS_HOT_INLINE math::Vector direction(int c, const math::Vector &q) {
    chain.pull_back(q, c, in);
    math::Vector p = in.at[0];
    if (time)
      p = turn_by_column<W, H>(*time, c, p);
    if (drifting)
      p = Spacetime::rotate_by(
          p, drift * (1.0f - Spacetime::SamplingSurface<W>::time(c)));
    return p;
  }

  /**
   * @brief direction() for a pixel the draw lights.
   * @param c First-arm column whose sweep time the stages stand at.
   * @param q Unit screen direction.
   * @param p Receives the pulled-back direction.
   * @return False where the column precedes the state's birth, or a stage
   *         selecting copies by position does not send its own input point
   *         through the selected copy.
   */
  HS_HOT_INLINE bool pull(int c, const math::Vector &q, math::Vector &p) {
    if (c < birth)
      return false;
    p = direction(c, q);
    return chain.admits(in);
  }

  /** @brief Screen arc per shape-space arc at the last pulled direction.
   * @return The stages' stretch there. */
  float stretch() const { return in.stretch; }

  /**
   * @brief The screen cap whose pixels pull back into a shape-space cap at a
   *        column's sweep time.
   * @param c First-arm column.
   * @param cap Shape-space cap, its cosine in (-1, 1); receives the screen
   *        cap.
   * @return False under a rotated column-time state or drift, or where
   *         Scan::PullbackChain::display_cap() fails.
   */
  HS_HOT_INLINE bool display_cap(int c, math::SphericalCap &cap) const {
    return !time && !drifting && chain.display_cap(c, cap);
  }

  /**
   * @brief A sink plotting the last pulled pixel through the stages after the
   *        pulled-back ones.
   * @tparam Tail Stages after the pulled-back ones.
   * @param tail The stages.
   * @return Sink reading this object's stage inputs at each plot.
   */
  template <typename Tail> PulledBackPixel<W, Chain, Tail> sink(Tail &tail) {
    return {chain, tail, in};
  }

  /**
   * @brief A sink that pulls each plotted pixel back itself, for a draw that
   *        pulls back other directions between plots.
   * @tparam Tail Stages after the pulled-back ones.
   * @param tail The stages.
   * @return Sink recovering the stage inputs of each plotted pixel's centre.
   */
  template <typename Tail>
  PulledBackSink<W, H, Chain, Tail> pulling_sink(Tail &tail) {
    return {chain, tail};
  }

private:
  Chain &chain;              ///< Inverses of the selected copy.
  const ColumnBasis *time;   ///< Rotated column-time state, or null.
  int birth;                 ///< First lit first-arm column.
  math::Vector drift;        ///< Rotation vector carried over the frame.
  bool drifting;             ///< Whether drift is nonzero.
  typename Chain::Inputs in; ///< Stage inputs of the last pulled direction.
};

/**
 * @brief Runs a draw once per copy of a pipeline's pulled-back world stages,
 *        one of them with a per-pixel inverse.
 * @tparam W,H Canvas dimensions.
 * @tparam P Typed pipeline satisfying Scan::pulls_back_per_pixel.
 * @tparam DrawFn Callable `(MappedPixels<W, H, PullbackChain<W, H, P>> &,
 *         Tail &)`, Tail the stages after the pulled-back ones.
 * @param pipeline Pipeline whose leading world stages move the drawn points.
 * @param canvas Destination canvas.
 * @param time Column-time state the copies' pixels turn by, or null.
 * @param draw Draw evaluating each pixel along its pulled-back direction.
 * @details Copies composite as the stages' forward plots do, one after
 * another.
 */
template <int W, int H, typename P, typename DrawFn>
HS_FLASH_MEMBER void for_each_mapped_copy(P &pipeline, Canvas &canvas,
                                          const ColumnBasis *time,
                                          DrawFn &&draw) {
  static_assert(pulls_back_per_pixel<P>);
  using Chain = PullbackChain<W, H, P>;
  auto &tail = unmoved_tail(pipeline);
  ScratchScope scope(scratch_arena_b);
  Chain &chain = *scratch_arena_b.make<Chain>(pipeline, scratch_arena_b);
  const int copies = chain.copies();
  for (int copy = 0; copy < copies; ++copy) {
    chain.select(canvas, copy);
    MappedPixels<W, H, Chain> pixels(chain, time);
    draw(pixels, tail);
  }
}

} // namespace Scan
