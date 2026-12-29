/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <utility>
#include <type_traits>
#include <cmath>
#include <limits>

#include <algorithm>
#include "core/math/geometry.h"
#include "core/color/color.h"
#include "core/render/canvas.h"
#include "core/engine/concepts.h"
#include "core/memory.h"
#include "core/render/spacetime/pose_table.h"

/**
 * @file pipeline.h
 * @brief Pipeline composition: the filter-domain traits every stage derives
 * from, the pipeline-level trait surface, and the recursive Pipeline template
 * that folds a stage list down onto the canvas sink.
 */

namespace Filter {

/** @brief Combines spatial copy counts for a flattened walk.
 * @param head Copies at the current stage.
 * @param tail Copies in the remaining stages.
 * @return Number of copies representable by the walk index. */
inline int copy_count_product(int head, int tail) {
  const int64_t product = static_cast<int64_t>(head) * tail;
  HS_CHECK(product <= std::numeric_limits<int>::max(),
           "spatial copy count exceeds int range");
  return static_cast<int>(product);
}

/** @brief Trail samples at or below this alpha emit no pixels. */
inline constexpr float TRAIL_EMIT_ALPHA_FLOOR = 0.001f;

/** @brief Callback that forwards a 2D plot (x, y, pixel, age, alpha) downstream. */
using PassFn2D = FunctionRef<void(float, float, const ::Pixel &, float, float)>;
/** @brief Callback that forwards a 3D plot (vector, pixel, age, alpha) downstream. */
using PassFn3D =
    FunctionRef<void(const math::Vector &, const ::Pixel &, float, float)>;

/**
 * @brief Rounds a sub-pixel column to its pixel center and wraps it into [0, W).
 * @tparam W Canvas width in columns.
 * @param x Column coordinate; must round into [-W, 2W).
 * @return The wrapped integer column.
 */
template <int W>
__attribute__((always_inline)) inline int round_wrap_column(float x) {
  // Non-finite x makes the int cast below UB and bypasses the wrap.
  HS_AUDIT_CHECK(std::isfinite(x));
  HS_AUDIT_CHECK(x > -W - 0.5f && x < 2 * W - 0.5f);
  const float xr = std::round(x);
  return math::fast_wrap(static_cast<int>(xr), W);
}

/**
 * @brief Rounds a sub-pixel row to its nearest pixel row.
 * @tparam H Canvas height in rows.
 * @param y Row coordinate.
 * @return The rounded row, which may lie outside [0, H): rows never wrap.
 */
template <int H> __attribute__((always_inline)) inline int round_row(float y) {
  // Non-finite y makes the int cast below UB.
  HS_AUDIT_CHECK(std::isfinite(y));
  // Bounded only so the cast below stays in range.
  HS_AUDIT_CHECK(y >= -H && y < 2 * H);
  return static_cast<int>(std::round(y));
}

/**
 * @brief Trait base every filter stage derives from, tagging its domain and
 * whether it carries state across frames.
 * @tparam Is2d True for a screen-space stage, false for a world-space one.
 * @tparam HasHistory True when the stage keeps state between frames.
 * @details A stage overrides any trait by redeclaring it.
 * `is_terminal`: writes the Canvas directly; must be the last stage, and its
 * flush is `flush(Canvas&, float)`.
 * `terminal_replaces`: a terminal that overwrites the whole frame; the effect
 * must call `Pipeline::begin_frame()` before the frame's plot() calls (at
 * alpha >= 1 the terminal pass overwrites every pixel), or
 * `Pipeline::begin_split_frame()` before them and `Pipeline::finish_frame()`
 * after. The split route also requires `flush_split(Canvas&, float)` and
 * `finish(Canvas&)` on the terminal. History stages ahead of it flush through
 * the frame either route returns.
 * `emits_nonunit_world`: flush re-emits points off the unit sphere; the
 * pipeline renormalizes them when a `requires_unit_world_input` stage follows.
 * `emits_pixel_centers` must not precede `requires_subpixel_input`.
 * `crosses_segments`: output can move between segment bands, forcing a
 * full-canvas render. `reads_outside_band`: samples pixels outside the display
 * band, so those are cleared too. Both default to `has_history`.
 * `segment_margin`: how far, in pixels, a tap can land from its plotted
 * position. `is_pipeline`: a whole pipeline, not listable inside `Pipeline<>`.
 * `world_transform_is_identity`: world points pass unmoved (masking or
 * recoloring allowed), so the clip cull may use source geometry; a moving world
 * stage must define `cull_edge` or set `crosses_segments`.
 * `rigid_world_transform`: preserves geodesics without per-sample color or
 * alpha changes, so the transform can run at edge controls.
 * `has_temporal_motion`: the world transform varies within a frame.
 */
template <bool Is2d, bool HasHistory> struct FilterTraits {
  static constexpr int domain_rank =
      Is2d ? 1 : 0;                               /**< World-to-screen order. */
  static constexpr bool is_2d = Is2d;             /**< Screen-space stage. */
  static constexpr bool has_history = HasHistory; /**< Retains prior frames. */
  static constexpr bool is_pipeline = false;      /**< Whole-pipeline marker. */
  static constexpr bool is_terminal = false;      /**< Ends the stage chain. */
  static constexpr bool terminal_replaces = false; /**< Overwrites its input. */
  static constexpr bool emits_nonunit_world =
      false; /**< Flush may leave unit sphere. */
  static constexpr bool requires_unit_world_input =
      false; /**< Assumes unit input. */
  static constexpr bool emits_pixel_centers =
      false; /**< Quantizes screen taps. */
  static constexpr bool requires_subpixel_input =
      false; /**< Uses fractional taps. */
  static constexpr bool crosses_segments =
      has_history; /**< Moves across bands. */
  static constexpr bool reads_outside_band =
      has_history; /**< Samples other bands. */
  static constexpr bool world_transform_is_identity =
      is_2d; /**< Preserves world points. */
  static constexpr bool rigid_world_transform = is_2d; ///< Safe at controls.
  static constexpr bool has_temporal_motion =
      false; /**< Evaluates world motion over a frame. */
  static constexpr int segment_margin =
      0; /**< Maximum screen-space displacement. */
};

/** @brief Trait indicating a filter operates in 2D screen space. */
using Is2D = FilterTraits<true, false>;
/** @brief Trait indicating a filter operates in 3D world space. */
using Is3D = FilterTraits<false, false>;
/** @brief Trait indicating a filter operates on the pixel domain. */
struct IsPixel : Is2D {
  /// Pixel domain: after world (0) and screen (1).
  static constexpr int domain_rank = 2;
};
/** @brief Trait indicating a 2D filter that maintains state/history. */
using Is2DWithHistory = FilterTraits<true, true>;
/** @brief Trait indicating a 3D filter that maintains state/history. */
using Is3DWithHistory = FilterTraits<false, true>;

/**
 * @brief Trait base for a screen-space sink that stands in for a whole Pipeline
 * instead of running as a stage inside one.
 * @details Carries the stage vocabulary, so a sink listed in `Pipeline<>` is
 * rejected by the `is_pipeline` assert.
 */
struct IsPipelineSink : FilterTraits<true, false> {
  static constexpr bool is_pipeline = true; ///< Stands in for a whole pipeline.
};

/**
 * @brief The pipeline-level trait surface a whole pipeline answers, as opposed
 *        to the stage vocabulary in FilterTraits.
 * @details A direct sink must mirror every member: `requires`-guarded readers
 * silently drop their fast path when one is missing.
 */
template <typename T>
concept PipelineFoldSurface = requires {
  requires std::is_same_v<decltype(T::is_2d), const bool>;
  requires std::is_same_v<decltype(T::is_pipeline), const bool>;
  requires std::is_same_v<decltype(T::terminal_replaces), const bool>;
  requires std::is_same_v<decltype(T::any_crosses_segments), const bool>;
  requires std::is_same_v<decltype(T::any_reads_outside_band), const bool>;
  requires std::is_same_v<decltype(T::any_2d_history), const bool>;
  requires std::is_same_v<decltype(T::any_3d_history), const bool>;
  requires std::is_same_v<decltype(T::has_world_cull), const bool>;
  requires std::is_same_v<decltype(T::has_world_stage), const bool>;
  requires std::is_same_v<decltype(T::world_transform_is_identity), const bool>;
  requires std::is_same_v<decltype(T::rigid_world_stages), const bool>;
  requires std::is_same_v<decltype(T::column_taps_ready), const bool>;
  requires std::is_same_v<decltype(T::column_taps_local), const bool>;
  requires std::is_same_v<decltype(T::has_temporal_motion), const bool>;
  requires std::is_same_v<decltype(T::table_world_stages), const bool>;
  requires std::is_same_v<decltype(T::direct_raster_path), const bool>;
  requires std::is_same_v<decltype(T::segment_margin), const int>;
  requires std::is_same_v<decltype(T::total_segment_margin), const int>;
};

/** @brief Arena storage initialization shared by pipelines and direct sinks. */
template <typename T>
concept PipelineStorageSurface =
    PipelineFoldSurface<T> &&
    requires(T &sink, Arena &arena) { sink.init_storage(arena); };

/** @brief Probe callable for has_cull_edge detection. */
struct PipelineCullEdgeProbe {
  /**
   * @brief Accepts every edge.
   * @return Always true.
   */
  bool operator()(const math::Vector &, const math::Vector &,
                  const math::Basis *) const {
    return true;
  }
};

/** @brief Whether a filter stage transforms edges before clip culling. */
template <typename Stage>
inline constexpr bool has_cull_edge =
    requires(const Stage &stage, const math::Vector &v, const math::Basis *pb) {
      stage.cull_edge(v, v, pb, PipelineCullEdgeProbe{});
    };

} // namespace Filter

/**
 * @brief Folds a filter pipeline's compile-time segment traits into an
 *        EffectConfig.
 * @tparam PipelineT Filter pipeline or direct sink satisfying
 *         Filter::PipelineFoldSurface.
 * @param base Config carrying the effect's own flags, including any full_frame,
 *        reads_outside_band, margin or required_margin requirements.
 * @return @p base with full_frame, reads_outside_band, replaces_frame, margin
 *         and required_margin requirements combined in; other fields are
 *         untouched.
 * @details Each field is a minimum requirement, so the fold only widens @p base.
 */
template <Filter::PipelineFoldSurface PipelineT>
constexpr EffectConfig pipeline_config(EffectConfig base = {}) {
  base.full_frame = base.full_frame || PipelineT::any_crosses_segments;
  base.reads_outside_band =
      base.reads_outside_band || PipelineT::any_reads_outside_band;
  base.replaces_frame = base.replaces_frame || PipelineT::terminal_replaces;
  base.margin = std::max(base.margin, PipelineT::total_segment_margin);
  base.required_margin =
      std::max(base.required_margin, PipelineT::total_segment_margin);
  return base;
}

/**
 * @brief Recursive template pipeline for processing render commands.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam Filters Ordered list of filter stages to chain.
 * @details Chains filters together, routing 2D and 3D plot commands.
 */
template <int W, int H, typename... Filters> struct Pipeline;

/**
 * @brief Plot-capable state returned after a replacing terminal is flushed.
 * @tparam PipelineT Owning pipeline type.
 * @details A private pipeline base returned by reference from begin_frame()
 * or begin_split_frame().
 * It has no terminal flush. History stages ahead of the terminal flush through
 * it, so their re-emissions land on the terminal's frame. Callers must not
 * invoke either entry point again after plotting.
 */
template <typename PipelineT> class PreparedTerminalFrame {
  PipelineT &pipeline() { return static_cast<PipelineT &>(*this); }
  const PipelineT &pipeline() const {
    return static_cast<const PipelineT &>(*this);
  }

protected:
  PreparedTerminalFrame() = default;
  PreparedTerminalFrame(const PreparedTerminalFrame &) = default;
  PreparedTerminalFrame(PreparedTerminalFrame &&) = default;

public:
  /** @brief The owning pipeline's first stage.
   * @return The stage. */
  auto &head() { return pipeline().head(); }

  /** @brief The prepared frame of the stages after the first.
   * @tparam Owner The owning pipeline type, deferred until called.
   * @return The rest of the owning pipeline, plot-capable while this frame
   *         is. */
  template <typename Owner = PipelineT>
  PreparedTerminalFrame<typename Owner::Next> &next_frame() {
    return pipeline().next;
  }

  /// The first stage runs in screen space.
  static constexpr bool is_2d = PipelineT::is_2d;
  /// Whole-pipeline marker.
  static constexpr bool is_pipeline = PipelineT::is_pipeline;
  /// Whether the terminal overwrites the frame.
  static constexpr bool terminal_replaces = PipelineT::terminal_replaces;
  /// No stage moves world points.
  static constexpr bool world_transform_is_identity =
      PipelineT::world_transform_is_identity;
  /// World stages can be evaluated at geometric controls.
  static constexpr bool rigid_world_stages = PipelineT::rigid_world_stages;
  /// World stages consist of one pose-table rotation at most.
  static constexpr bool table_world_stages = PipelineT::table_world_stages;
  /// The first screen stage anti-aliases.
  static constexpr bool column_taps_ready = PipelineT::column_taps_ready;
  /// Stages following the first splat leave its taps in their column.
  static constexpr bool column_taps_local = PipelineT::column_taps_local;
  /// Some stage evaluates world motion over a frame.
  static constexpr bool has_temporal_motion = PipelineT::has_temporal_motion;
  /// Writes the framebuffer through a cached base.
  static constexpr bool direct_raster_path = PipelineT::direct_raster_path;
  /// Some stage moves output across bands.
  static constexpr bool any_crosses_segments = PipelineT::any_crosses_segments;
  /// Some stage samples outside the band.
  static constexpr bool any_reads_outside_band =
      PipelineT::any_reads_outside_band;
  /// Some screen-space stage keeps history.
  static constexpr bool any_2d_history = PipelineT::any_2d_history;
  /// Some world-space stage keeps history.
  static constexpr bool any_3d_history = PipelineT::any_3d_history;
  /// Clip culling runs through the pipeline.
  static constexpr bool has_world_cull = PipelineT::has_world_cull;
  /// Some stage runs in world space.
  static constexpr bool has_world_stage = PipelineT::has_world_stage;
  /// Maximum tap displacement, in pixels.
  static constexpr int segment_margin = PipelineT::segment_margin;
  /// Summed stage displacement, in pixels.
  static constexpr int total_segment_margin = PipelineT::total_segment_margin;

  /**
   * @brief Flushes the 2D history stages ahead of the terminal.
   * @param cv Target canvas.
   * @param trailFn Callback producing trail color/alpha per screen point.
   * @param alpha Global blend alpha in [0, 1].
   */
  void flush(Canvas &cv, const ScreenTrailRef &trailFn, float alpha) {
    pipeline().flush_history(cv, trailFn, alpha);
  }

  /**
   * @brief Flushes the 3D history stages ahead of the terminal.
   * @param cv Target canvas.
   * @param trailFn Callback producing trail color/alpha per world point.
   * @param alpha Global blend alpha in [0, 1].
   */
  void flush(Canvas &cv, const WorldTrailRef &trailFn, float alpha) {
    pipeline().flush_history(cv, trailFn, alpha);
  }

  /**
   * @brief Flushes both history domains ahead of the terminal.
   * @param cv Target canvas.
   * @param worldFn Callback producing trail color/alpha per world point.
   * @param screenFn Callback producing trail color/alpha per screen point.
   * @param alpha Global blend alpha in [0, 1].
   */
  void flush(Canvas &cv, const WorldTrailRef &worldFn,
             const ScreenTrailRef &screenFn, float alpha) {
    pipeline().flush_history(cv, worldFn, screenFn, alpha);
  }

  /**
   * @brief Plots at pixel coordinates through the prepared pipeline.
   * @param cv Target canvas.
   * @param x Column coordinate in pixels.
   * @param y Row coordinate in pixels.
   * @param c Source color.
   * @param age Temporal age channel (frames).
   * @param alpha Blend alpha in [0, 1].
   */
  void plot(Canvas &cv, float x, float y, const ::Pixel &c, float age,
            float alpha) {
    pipeline().plot_prepared(cv, x, y, c, age, alpha);
  }

  /**
   * @brief Plots at pixel coordinates through the prepared pipeline.
   * @param cv Target canvas.
   * @param x Column coordinate in pixels.
   * @param y Row coordinate in pixels.
   * @param c Source color.
   * @param age Temporal age channel (frames).
   * @param alpha Blend alpha in [0, 1].
   */
  void plot(Canvas &cv, int x, int y, const ::Pixel &c, float age,
            float alpha) {
    pipeline().plot_prepared(cv, x, y, c, age, alpha);
  }

  /**
   * @brief Plots at world position through the prepared pipeline.
   * @param cv Target canvas.
   * @param v Unit world position.
   * @param c Source color.
   * @param age Temporal age channel (frames).
   * @param alpha Blend alpha in [0, 1].
   */
  void plot(Canvas &cv, const math::Vector &v, const ::Pixel &c, float age,
            float alpha) {
    pipeline().plot_prepared(cv, v, c, age, alpha);
  }

  /** @brief Plots a source sample at an explicit frame fraction.
   * @param cv Target canvas.
   * @param v Source point.
   * @param c Source color.
   * @param age Age register.
   * @param alpha Source opacity.
   * @param t Frame fraction.
   * @return Projected column, or NaN when a world stage drops the sample. */
  float plot_at(Canvas &cv, const math::Vector &v, const ::Pixel &c, float age,
                float alpha, float t) {
    return pipeline().plot_at_prepared(cv, v, c, age, alpha, t);
  }

  /** @brief Plots geometry whose world stages have already been evaluated.
   * @param cv Frame context.
   * @param v Transformed point.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction.
   * @return Projected column. */
  float plot_transformed_at(Canvas &cv, const math::Vector &v, const ::Pixel &c,
                            float age, float alpha, float t) {
    return pipeline().plot_transformed_at_prepared(cv, v, c, age, alpha, t);
  }

  /** @brief Emits a projected sample through screen stages.
   * @param cv Frame context.
   * @param p Projected column and row.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction.
   * @return Projected column. */
  float plot_projected_at(Canvas &cv, math::PixelCoords p, const ::Pixel &c,
                          float age, float alpha, float t) {
    return pipeline().plot_projected_at_prepared(cv, p, c, age, alpha, t);
  }

  /** @brief Emits the anti-alias taps a projected sample lands in one column.
   * @param cv Frame context.
   * @param p Projected column and row.
   * @param column Wrapped destination column.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction carried to later screen stages. */
  void plot_column_at(Canvas &cv, math::PixelCoords p, int column,
                      const ::Pixel &c, float age, float alpha, float t)
    requires column_taps_ready
  {
    pipeline().plot_column_at_prepared(cv, p, column, c, age, alpha, t);
  }

  /** @brief Evaluates world stages without projection or history recording.
   * @param cv Frame context.
   * @param v Source point.
   * @param t Frame fraction.
   * @return Transformed world point. */
  math::Vector world_at(Canvas &cv, const math::Vector &v, float t) {
    return pipeline().world_at(cv, v, t);
  }

  /** @brief Evaluates timed world stages with optional history recording.
   * @tparam Cont World sample continuation.
   * @param cv Frame context.
   * @param v Source point.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction.
   * @param record Whether to record history.
   * @param cont Receives each transformed sample. */
  template <typename Cont>
  HS_HOT_INLINE void world_sample_at(Canvas &cv, const math::Vector &v,
                                     const ::Pixel &c, float age, float alpha,
                                     float t, bool record, Cont &&cont) {
    pipeline().world_sample_at(cv, v, c, age, alpha, t, record,
                               std::forward<Cont>(cont));
  }

  /** @brief Records a timed source sample in world history.
   * @param cv Frame context.
   * @param v Source point.
   * @param age Sample age.
   * @param t Frame fraction. */
  HS_HOT_INLINE void record_world_sample(Canvas &cv, const math::Vector &v,
                                         float age, float t) {
    pipeline().record_world_sample(cv, v, age, t);
  }

  /** @brief Projects a timed source point without plotting or recording.
   * @param cv Frame context.
   * @param v Source point.
   * @param t Frame fraction.
   * @return Column and row after the world stages. */
  math::PixelCoords probe(Canvas &cv, const math::Vector &v, float t) {
    return pipeline().probe(cv, v, t);
  }

  /** @brief Sum of the motion bounds of the stages that define `sweep_arc()`;
   * a stage without one contributes nothing.
   * @return Angular bound in radians. */
  float sweep_arc() const { return pipeline().sweep_arc(); }

  /** @brief The world stages' poses by column time.
   * @param cv Frame context.
   * @return The table of the stage that keeps one, or null. */
  const Spacetime::PoseTable *pose_table(const Canvas &cv) {
    return pipeline().pose_table(cv);
  }

  /** @brief Number of spatial copies in the prepared pipeline.
   * @return Product of the copy counts of stages that select copies. */
  int copy_count() const { return pipeline().copy_count(); }
  /** @brief Selects one spatial copy for timed evaluation.
   * @param copy Flattened copy index. */
  void select_copy(int copy) { pipeline().select_copy(copy); }

  /** @brief Culls endpoint geometry against a motion-padded predicate.
   * @param a,b Edge endpoints.
   * @param pb Optional planar basis.
   * @param pred Motion-padded visibility predicate.
   * @return Whether the transformed edge can reach the cull region. */
  template <typename Pred>
  HS_HOT_FLASH_MEMBER bool
  could_intersect_timed_clip(const math::Vector &a, const math::Vector &b,
                             const math::Basis *pb, Pred &&pred) const {
    return pipeline().could_intersect_timed_clip(a, b, pb, pred);
  }

  /**
   * @brief Clip-cull test through the pipeline's world stages.
   * @tparam Pred Predicate `bool(const Vector&, const Vector&, const Basis*)`.
   * @param a Edge start.
   * @param b Edge end.
   * @param planar_basis Planar basis of the edge, or null.
   * @param pred Rasterizer row-span vs clip-band test.
   * @return False when the edge cannot reach the clip band.
   */
  template <typename Pred>
  bool could_intersect_clip(const math::Vector &a, const math::Vector &b,
                            const math::Basis *planar_basis,
                            Pred &&pred) const {
    return pipeline().could_intersect_clip(a, b, planar_basis,
                                           std::forward<Pred>(pred));
  }

  /** @brief Visits world poses used to space the still raster's samples.
   * @param a,b Source position and tangent.
   * @param pb Optional source basis.
   * @param pred Sampling-pose visitor.
   * @return The visitor's combined verdict. */
  template <typename Pred>
  bool sampling_edge(const math::Vector &a, const math::Vector &b,
                     const math::Basis *pb, Pred &&pred) const {
    return pipeline().sampling_edge(a, b, pb, std::forward<Pred>(pred));
  }
};

/**
 * @brief Terminal node of the pipeline (base case). Writes final pixels to the
 * Canvas.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 */
HS_O3_BEGIN
template <int W, int H> struct Pipeline<W, H> {
  template <int, int, typename...> friend struct Pipeline;

  /// Pixel domain: last in stage order.
  static constexpr int domain_rank = Filter::IsPixel::domain_rank;
  static constexpr bool is_2d = true;       ///< Screen-space terminal.
  static constexpr bool is_pipeline = true; ///< Whole-pipeline marker.
  /// Writes through Canvas, not a cached base.
  static constexpr bool direct_raster_path = false;
  static constexpr bool is_terminal = false; ///< No terminal stage.
  // Stage vocabulary, so a nested Pipeline reaches the is_pipeline diagnostic.
  static constexpr bool has_history = false;       ///< No stage keeps history.
  static constexpr bool terminal_replaces = false; ///< No replacing terminal.
  /// Emits unit world points.
  static constexpr bool emits_nonunit_world = false;
  /// Accepts any world point.
  static constexpr bool requires_unit_world_input = false;
  /// Keeps sub-pixel coordinates.
  static constexpr bool emits_pixel_centers = false;
  /// Accepts integer coordinates.
  static constexpr bool requires_subpixel_input = false;
  static constexpr bool crosses_segments = false; ///< Output stays in its band.
  /// Never samples outside the band.
  static constexpr bool reads_outside_band = false;
  /// World points pass unmoved.
  static constexpr bool world_transform_is_identity = true;
  static constexpr bool rigid_world_stages =
      true; ///< No world transformations.
  /// No world transformations, so no pose table.
  static constexpr bool table_world_stages = true;
  /// No anti-aliasing stage emits column taps.
  static constexpr bool column_taps_ready = false;
  /// No splat owns the column taps.
  static constexpr bool column_taps_local = false;
  /// No world motion over a frame.
  static constexpr bool has_temporal_motion = false;
  static constexpr int segment_margin = 0; ///< No tap displacement.
  /// No stage crosses bands.
  static constexpr bool any_crosses_segments = false;
  /// No stage samples outside the band.
  static constexpr bool any_reads_outside_band = false;
  static constexpr int total_segment_margin = 0; ///< No tap displacement.
  static constexpr bool any_2d_history = false;  ///< No screen-space history.
  static constexpr bool any_3d_history = false;  ///< No world-space history.
  /// No screen-space trail stage.
  static constexpr bool any_2d_trails = false;
  /** @brief No stage re-emits clip-cull edges. */
  static constexpr bool has_world_cull = false;
  /** @brief No stage runs in world space. */
  static constexpr bool has_world_stage = false;
  /** @brief Occurrences of stage type T in this pipeline (base case: none). */
  template <typename T> static constexpr int stage_count = 0;

  /** @brief Rejects suffix lookup for an absent stage.
   * @tparam T Stage type.
   * @return Never returns; instantiation is a hard error. */
  template <typename T> HS_HOT_INLINE auto &after() {
    static_assert(!sizeof(T *), "Filter type T not found in Pipeline");
    return *this;
  }

  /**
   * @brief Type-safe filter accessor (base case: T not found).
   * @tparam T Filter type being looked up.
   * @return Never returns; instantiation is a hard error.
   */
  template <typename T> T &get() {
    static_assert(!sizeof(T *), "Filter type T not found in Pipeline");
  }
  /**
   * @brief Type-safe const filter accessor (base case: T not found).
   * @tparam T Filter type being looked up.
   * @return Never returns; instantiation is a hard error.
   */
  template <typename T> const T &get() const {
    static_assert(!sizeof(T *), "Filter type T not found in Pipeline");
  }

  /**
   * @brief Writes an integer-coordinate 2D sample to the canvas (sink).
   * @param cv Target canvas.
   * @param x Column in [-W, 2W); wrapped into [0, W) before writing.
   * @param y Row index in pixels.
   * @param c Source color to blend in.
   * @param alpha Blend alpha in [0, 1].
   * @details The unnamed float parameter is the unused age channel.
   */
  void plot(Canvas &cv, int x, int y, const ::Pixel &c, float, float alpha) {
    // Producer must keep x in [-W, 2W); fast_wrap corrects only a single ±W offset.
    HS_AUDIT_CHECK(x >= -W && x < 2 * W);
    if (!cv.clip_contains_y(y))
      return;
    int xi = math::fast_wrap(x, W);
    if (!cv.clip_contains_x(xi))
      return;
    plot_in_bounds(cv, xi, y, c, 0.0f, alpha);
  }

  /**
   * @brief Writes a sample whose integer coordinates are already clip-tested.
   * @param cv Target canvas.
   * @param x Column in [0, W), inside the clip.
   * @param y Row inside the clip.
   * @param c Source color.
   * @param alpha Blend alpha in [0, 1].
   */
  void plot_in_bounds(Canvas &cv, int x, int y, const ::Pixel &c, float,
                      float alpha) {
    HS_PROFILE_DEEP(filter_blend);
    HS_AUDIT_CHECK(x >= 0 && x < W && cv.clip_contains_x(x));
    HS_AUDIT_CHECK(cv.clip_contains_y(y));
    ::Pixel &dst = cv(x, y);
    if (alpha >= 1.0f) {
      dst = c;
      return;
    }
    dst = blend_alpha(alpha)(dst, c);
  }

  /**
   * @brief Writes a splat's taps, clip-testing each row and column once.
   * @tparam TapsT Splat taps (`Filter::Screen::SplatTaps`).
   * @param cv Target canvas.
   * @param t Taps.
   * @param c Source color.
   * @param alpha Source opacity.
   * @param cutoff Coverage at or below which a tap is skipped.
   * @details Writes what plotting each tap in row-major order writes.
   */
  template <typename TapsT>
  HS_HOT_INLINE void plot_taps(Canvas &cv, const TapsT &t, const ::Pixel &c,
                               float alpha, float cutoff) {
    const bool left = cv.clip_contains_x(t.x0);
    const bool right = cv.clip_contains_x(t.x1);
    if (t.y0_physical && cv.clip_contains_y(t.y0)) {
      if (left && t.v00 > cutoff)
        plot_in_bounds(cv, t.x0, t.y0, c, 0.0f, alpha * t.v00);
      if (right && t.v10 > cutoff)
        plot_in_bounds(cv, t.x1, t.y0, c, 0.0f, alpha * t.v10);
    }
    if (t.y1_physical && cv.clip_contains_y(t.y1)) {
      if (left && t.v01 > cutoff)
        plot_in_bounds(cv, t.x0, t.y1, c, 0.0f, alpha * t.v01);
      if (right && t.v11 > cutoff)
        plot_in_bounds(cv, t.x1, t.y1, c, 0.0f, alpha * t.v11);
    }
  }

  /**
   * @brief Writes a float-coordinate 2D sample to the canvas (sink).
   * @param cv Target canvas.
   * @param x Column; must round into [-W, 2W), then wrapped. Rounding, not
   * flooring: a producer that may instead reach Screen::splat_taps must also
   * stay at or above -W.
   * @param y Row; rounded to nearest pixel.
   * @param c Source color to blend in.
   * @param alpha Blend alpha in [0, 1].
   * @details The unnamed float parameter is the unused age channel.
   */
  void plot(Canvas &cv, float x, float y, const ::Pixel &c, float,
            float alpha) {
    const int yi = Filter::round_row<H>(y);
    if (!cv.clip_contains_y(yi))
      return;
    const int xi = Filter::round_wrap_column<W>(x);
    if (!cv.clip_contains_x(xi))
      return;
    plot_in_bounds(cv, xi, yi, c, 0.0f, alpha);
  }

  /**
   * @brief Projects a 3D point to screen space and writes it (sink).
   * @param cv Target canvas.
   * @param v World-space point on the unit sphere.
   * @param c Source color to blend in.
   * @param age Temporal age channel (frames).
   * @param alpha Blend alpha in [0, 1].
   */
  void plot(Canvas &cv, const math::Vector &v, const ::Pixel &c, float age,
            float alpha) {
    auto p = math::vector_to_pixel<W, H>(v);
    plot(cv, p.x, p.y, c, age, alpha);
  }

  /** @brief Plots an explicitly timed world point at the terminal.
   * @param cv Target canvas.
   * @param v World point.
   * @param c Source color.
   * @param age Age register.
   * @param alpha Source opacity.
   * @return Projected column. */
  float plot_at(Canvas &cv, const math::Vector &v, const ::Pixel &c, float age,
                float alpha, float) {
    const auto p = math::vector_to_pixel<W, H>(v);
    plot(cv, p.x, p.y, c, age, alpha);
    return p.x;
  }

  /** @brief Plots geometry whose world stages have already been evaluated.
   * @param cv Frame context.
   * @param v Transformed point.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction.
   * @return Projected column. */
  float plot_transformed_at(Canvas &cv, const math::Vector &v, const ::Pixel &c,
                            float age, float alpha, float t) {
    return plot_at(cv, v, c, age, alpha, t);
  }

  /** @brief Emits a projected sample through screen stages.
   * @param cv Frame context.
   * @param p Projected column and row.
   * @param c,age,alpha Shading registers.
   * @return Projected column. */
  HS_HOT_INLINE float plot_projected_at(Canvas &cv, math::PixelCoords p,
                                        const ::Pixel &c, float age,
                                        float alpha, float) {
    plot(cv, p.x, p.y, c, age, alpha);
    return p.x;
  }

  /** @brief Returns the terminal world point without projection.
   * @param v Source point.
   * @return Unchanged world point. */
  math::Vector world_at(Canvas &, const math::Vector &v, float) { return v; }

  /** @brief Hands a world point and its registers to a continuation.
   * @tparam Cont Callable `(const math::Vector &, const ::Pixel &, float age,
   *         float alpha)`.
   * @param v World point.
   * @param c,age,alpha Shading registers.
   * @param cont Continuation. */
  template <typename Cont>
  void world_sample_at(Canvas &, const math::Vector &v, const ::Pixel &c,
                       float age, float alpha, float, bool, Cont &&cont) {
    cont(v, c, age, alpha);
  }

  /** @brief Projects a world point without plotting.
   * @param v World point.
   * @return Column and row. */
  math::PixelCoords probe(Canvas &, const math::Vector &v, float) {
    return math::vector_to_pixel<W, H>(v);
  }

  /** @brief Angular bound of the identity transform.
   * @return Zero radians. */
  float sweep_arc() const { return 0.0f; }

  /** @brief The terminal's pose table.
   * @return Null: the identity has no poses. */
  const Spacetime::PoseTable *pose_table(const Canvas &) { return nullptr; }

  /** @brief Terminates timed source-history recording. */
  void record_world_sample(Canvas &, const math::Vector &, float, float) {}

  /** @brief Number of terminal spatial copies.
   * @return One. */
  int copy_count() const { return 1; }
  /** @brief Selects the terminal identity copy.
   * @param copy Unused identity index. */
  void select_copy(int copy) { (void)copy; }

  /** @brief Evaluates a motion-padded predicate on the terminal edge.
   * @param a,b Edge endpoints.
   * @param pb Optional planar basis.
   * @param pred Motion-padded visibility predicate.
   * @return The predicate's result. */
  template <typename Pred>
  HS_HOT_FLASH_MEMBER bool
  could_intersect_timed_clip(const math::Vector &a, const math::Vector &b,
                             const math::Basis *pb, Pred &&pred) const {
    return pred(a, b, pb);
  }

private:
  /** @brief Writes a timed screen sample at the terminal.
   * @param cv Target canvas.
   * @param x Column coordinate.
   * @param y Row coordinate.
   * @param c Source color.
   * @param age Age register.
   * @param alpha Source opacity. */
  void plot_screen_at(Canvas &cv, float x, float y, const ::Pixel &c, float age,
                      float alpha, float) {
    plot(cv, x, y, c, age, alpha);
  }

  template <typename... Args>
  HS_HOT_INLINE float plot_at_prepared(Canvas &cv, Args &&...args) {
    return plot_at(cv, std::forward<Args>(args)...);
  }
  template <typename... Args>
  HS_HOT_INLINE float plot_transformed_at_prepared(Canvas &cv, Args &&...args) {
    return plot_transformed_at(cv, std::forward<Args>(args)...);
  }
  template <typename... Args>
  HS_HOT_INLINE float plot_projected_at_prepared(Canvas &cv, Args &&...args) {
    return plot_projected_at(cv, std::forward<Args>(args)...);
  }
  template <typename... Args> void plot_prepared(Canvas &cv, Args &&...args) {
    plot(cv, std::forward<Args>(args)...);
  }

public:
  /**
   * @brief Trail flush (base case: no stage to flush).
   * @tparam TrailFn ScreenTrailRef or WorldTrailRef.
   * @details Reached only from outside the pipeline; the recursion runs
   * through flush_stages().
   */
  template <typename TrailFn> void flush(Canvas &, const TrailFn &, float) {
    static_assert(
        !sizeof(TrailFn *),
        "Wrong flush() domain: this Pipeline has no filter stages, so "
        "it carries no history and this overload emits nothing. Drop "
        "the flush() call, or add the history stage it was meant for.");
  }
  /**
   * @brief Terminal-stage flush (base case: no stage to flush).
   * @tparam T Unused; carries the dependent-false guard.
   */
  template <typename T = void> void flush(Canvas &, float) {
    static_assert(
        !sizeof(T *),
        "Wrong flush() domain: this Pipeline has no filter stages, so "
        "it has no terminal stage and this overload emits nothing. "
        "Drop the flush() call, or add Pixel::Feedback and use begin_frame().");
  }

  /** @brief Terminates the recursive arena-storage walk. */
  void init_storage(Arena &) {}

private:
  /** @brief Terminates the recursive screen-trail flush walk. */
  void flush_stages(Canvas &, const ScreenTrailRef &, float) {}
  /** @brief Terminates the recursive world-trail flush walk. */
  void flush_stages(Canvas &, const WorldTrailRef &, float) {}
  /** @brief Terminates the recursive terminal-stage flush walk. */
  void flush_stages(Canvas &, float) {}
  /** @brief Terminates the recursive split-frame flush walk. */
  void split_stages(Canvas &, float) {}
  /** @brief Terminates the recursive split-frame finish walk. */
  void finish_stages(Canvas &) {}

public:
  /**
   * @brief Clip-cull terminal: the edge has cleared every world stage, so run
   *        the rasterizer's row-span vs clip-band test on it.
   * @tparam Pred Predicate `bool(const Vector&, const Vector&, const Basis*)`.
   * @param a Edge start, unit world position.
   * @param b Edge end, unit world position.
   * @param planar_basis Basis of a planar edge, or null for a geodesic.
   * @param pred Clip-band test.
   * @return pred(a, b, planar_basis).
   */
  template <typename Pred>
  bool could_intersect_clip(const math::Vector &a, const math::Vector &b,
                            const math::Basis *planar_basis,
                            Pred &&pred) const {
    return pred(a, b, planar_basis);
  }

  /** @brief Terminates still-raster sampling-pose traversal.
   * @param a,b Source position and tangent.
   * @param pb Optional source basis.
   * @param pred Sampling-pose visitor.
   * @return The visitor's verdict. */
  template <typename Pred>
  bool sampling_edge(const math::Vector &a, const math::Vector &b,
                     const math::Basis *pb, Pred &&pred) const {
    return pred(a, b, pb);
  }
};
HS_O3_END

/**
 * @brief Recursive pipeline case: applies Head, then forwards to the Tail.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam Head Filter stage applied at this level.
 * @tparam Tail Remaining filter stages.
 */
template <int W, int H, typename Head, typename... Tail>
struct Pipeline<W, H, Head, Tail...>
    : private Head,
      private PreparedTerminalFrame<Pipeline<W, H, Head, Tail...>> {
  template <typename> friend class PreparedTerminalFrame;
  template <int, int, typename...> friend struct Pipeline;

  using Next = Pipeline<W, H, Tail...>; ///< Pipeline of the Tail stages.
  Next next;                            ///< Tail stages, run after Head.

  static constexpr int domain_rank = Head::domain_rank; ///< Head's domain rank.
  static constexpr bool is_2d = Head::is_2d; ///< Head runs in screen space.
  static constexpr bool is_pipeline = true;  ///< Whole-pipeline marker.
  /// Writes through Canvas, not a cached base.
  static constexpr bool direct_raster_path = false;
  /// Some stage is terminal.
  static constexpr bool is_terminal = Head::is_terminal || Next::is_terminal;
  /// Some stage moves output across bands.
  static constexpr bool any_crosses_segments =
      Head::crosses_segments || Next::any_crosses_segments;
  /// Some stage samples outside the band.
  static constexpr bool any_reads_outside_band =
      Head::reads_outside_band || Next::any_reads_outside_band;
  // Chained stages displace already-displaced taps, so margins add.
  /// Summed stage segment_margin, in pixels.
  static constexpr int total_segment_margin =
      Head::segment_margin + Next::total_segment_margin;

  /// Stage-level view of any_crosses_segments.
  static constexpr bool crosses_segments = any_crosses_segments;
  /// Stage-level view of any_reads_outside_band.
  static constexpr bool reads_outside_band = any_reads_outside_band;
  /// Stage-level view of total_segment_margin.
  static constexpr int segment_margin = total_segment_margin;

  /// Some screen-space stage keeps history.
  static constexpr bool any_2d_history =
      (Head::has_history && Head::is_2d) || Next::any_2d_history;
  /// Some world-space stage keeps history.
  static constexpr bool any_3d_history =
      (Head::has_history && !Head::is_2d) || Next::any_3d_history;
  /// Some non-terminal screen-space stage keeps history its flush re-emits.
  static constexpr bool any_2d_trails =
      (Head::has_history && Head::is_2d && !Head::is_terminal) ||
      Next::any_2d_trails;
  // Stage vocabulary, so a nested Pipeline reaches the is_pipeline diagnostic.
  /// Some stage keeps history.
  static constexpr bool has_history = any_2d_history || any_3d_history;
  /// Some stage is a replacing terminal.
  static constexpr bool terminal_replaces =
      Head::terminal_replaces || Next::terminal_replaces;
  /// Some stage may leave the unit sphere.
  static constexpr bool emits_nonunit_world =
      Head::emits_nonunit_world || Next::emits_nonunit_world;
  /// Some stage assumes unit world input.
  static constexpr bool requires_unit_world_input =
      Head::requires_unit_world_input || Next::requires_unit_world_input;
  /// Some stage quantizes screen taps.
  static constexpr bool emits_pixel_centers =
      Head::emits_pixel_centers || Next::emits_pixel_centers;
  /// Some stage uses fractional taps.
  static constexpr bool requires_subpixel_input =
      Head::requires_subpixel_input || Next::requires_subpixel_input;
  /// Every stage leaves world points unmoved.
  static constexpr bool world_transform_is_identity =
      Head::world_transform_is_identity && Next::world_transform_is_identity;
  /// The first screen stage anti-aliases, so a projected sample can emit
  /// the taps it lands in one column.
  static constexpr bool column_taps_ready = [] {
    if constexpr (Head::is_2d)
      return requires { requires Head::has_boundary_splat; };
    else
      return requires { requires Next::column_taps_ready; };
  }();
  /// Stages following the first splat leave its taps in their column.
  static constexpr bool column_taps_local =
      Head::is_2d ? column_taps_ready && !Next::any_crosses_segments &&
                        Next::total_segment_margin == 0
                  : Next::column_taps_local;
  /// Every world stage preserves geodesics without per-sample color or alpha changes.
  static constexpr bool rigid_world_stages =
      Head::rigid_world_transform && Next::rigid_world_stages;
  /// World stages consist of one pose-table rotation at most.
  static constexpr bool table_world_stages =
      Head::is_2d ? Next::table_world_stages
                  : requires(Head &head, const Canvas &cv) {
                      head.pose_table(cv);
                    } && !Next::has_world_stage;
  /// Some stage evaluates world motion over a frame.
  static constexpr bool has_temporal_motion =
      Head::has_temporal_motion || Next::has_temporal_motion;

  /**
   * @brief True when any stage overrides cull_edge or moves world points, so
   *        clip culling must run through the pipeline rather than on raw
   *        geometry.
   */
  static constexpr bool has_world_cull = Filter::has_cull_edge<Head> ||
                                         !Head::world_transform_is_identity ||
                                         Next::has_world_cull;

  /**
   * @brief True when any stage runs in world space: screen coordinates handed
   *        to plot() are lifted through pixel_to_vector (not an exact inverse of
   *        vector_to_pixel), so a caller may not substitute precomputed screen
   *        coordinates for a world position.
   */
  static constexpr bool has_world_stage = !Head::is_2d || Next::has_world_stage;

  /** @brief Occurrences of stage type T across Head and the Tail. */
  template <typename T>
  static constexpr int stage_count =
      (std::is_same_v<Head, T> ? 1 : 0) + Next::template stage_count<T>;

  /**
   * @brief Forwarding-reference constructor: builds Head and the Tail in place.
   * @tparam HArg Argument type forwarded to Head's constructor.
   * @tparam TArgs Argument types forwarded to the remaining stages.
   * @param h Argument forwarded to Head's constructor.
   * @param t Arguments forwarded to the Tail pipeline's constructors.
   * @details The requires guard excludes Pipeline so this template does not
   * hijack copy construction.
   */
  template <typename HArg, typename... TArgs>
    requires(!std::is_same_v<std::remove_cvref_t<HArg>, Pipeline>)
  Pipeline(HArg &&h, TArgs &&...t)
      : Head(std::forward<HArg>(h)), next(std::forward<TArgs>(t)...) {}

  /** @brief Default-constructs every stage in the pipeline. */
  Pipeline() = default;

  /** @brief The stage this level applies.
   * @return Head. */
  const Head &head() const { return *this; }

  /** @brief The stage this level applies.
   * @return Head. */
  Head &head() { return *this; }

  /** @brief Returns the pipeline suffix following a unique stage.
   * @tparam T Stage type, occurring exactly once.
   * @return Reference to the pipeline after T. */
  template <typename T> HS_HOT_INLINE auto &after() {
    static_assert(stage_count<T> == 1,
                  "after<T>() requires exactly one matching Pipeline stage");
    if constexpr (std::is_same_v<Head, T>)
      return next;
    else
      return next.template after<T>();
  }

  /**
   * @brief Type-safe filter accessor: finds the stage of type T.
   * @tparam T Filter type to retrieve.
   * @return Reference to the stage of type T (recurses into the Tail if Head is
   * not T).
   */
  template <typename T> T &get() {
    static_assert(
        stage_count<T> <= 1,
        "Ambiguous get<T>(): this stage type is listed more than once, so "
        "get<T>() resolves to the first occurrence and the later ones are "
        "unreachable. Give each slot a distinct type (a trivial subclass "
        "inheriting the stage's constructors).");
    if constexpr (std::is_same_v<Head, T>) {
      return static_cast<T &>(*this);
    } else {
      return next.template get<T>();
    }
  }
  /**
   * @brief Type-safe const filter accessor: finds the stage of type T.
   * @tparam T Filter type to retrieve.
   * @return Const reference to the stage of type T.
   */
  template <typename T> const T &get() const {
    static_assert(
        stage_count<T> <= 1,
        "Ambiguous get<T>(): this stage type is listed more than once, so "
        "get<T>() resolves to the first occurrence and the later ones are "
        "unreachable. Give each slot a distinct type (a trivial subclass "
        "inheriting the stage's constructors).");
    if constexpr (std::is_same_v<Head, T>) {
      return static_cast<const T &>(*this);
    } else {
      return next.template get<T>();
    }
  }

  /**
   * @brief Hands @p arena to every stage that owns arena storage.
   * @param arena Persistent arena the storage-bearing stages allocate from.
   * @details Call from the effect's init(), after any configure_arenas(). The
   * arena and its allocations must outlive every subsequent pipeline use.
   */
  void init_storage(Arena &arena) {
    if constexpr (requires { Head::init_storage(arena, W); })
      Head::init_storage(arena, W);
    else if constexpr (requires { Head::init_storage(arena); })
      Head::init_storage(arena);
    next.init_storage(arena);
  }

  /**
   * @brief Plots at pixel coordinates through a non-replacing pipeline.
   * @param cv Target canvas.
   * @param x Column coordinate in pixels.
   * @param y Row coordinate in pixels.
   * @param c Source color.
   * @param age Temporal age channel (frames).
   * @param alpha Blend alpha in [0, 1].
   */
  void plot(Canvas &cv, float x, float y, const ::Pixel &c, float age,
            float alpha)
    requires(!terminal_replaces)
  {
    plot_prepared(cv, x, y, c, age, alpha);
  }

  /**
   * @brief Plots at pixel coordinates through a non-replacing pipeline.
   * @param cv Target canvas.
   * @param x Column coordinate in pixels.
   * @param y Row coordinate in pixels.
   * @param c Source color.
   * @param age Temporal age channel (frames).
   * @param alpha Blend alpha in [0, 1].
   */
  void plot(Canvas &cv, int x, int y, const ::Pixel &c, float age, float alpha)
    requires(!terminal_replaces)
  {
    plot_prepared(cv, x, y, c, age, alpha);
  }

  /**
   * @brief Plots at world position through a non-replacing pipeline.
   * @param cv Target canvas.
   * @param v Unit world position.
   * @param c Source color.
   * @param age Temporal age channel (frames).
   * @param alpha Blend alpha in [0, 1].
   */
  void plot(Canvas &cv, const math::Vector &v, const ::Pixel &c, float age,
            float alpha)
    requires(!terminal_replaces)
  {
    plot_prepared(cv, v, c, age, alpha);
  }

  /** @brief Plots a timed source sample through a non-replacing pipeline.
   * @param cv Frame context.
   * @param v Source point.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction.
   * @return Projected column, or NaN when a world stage drops the sample. */
  HS_HOT_INLINE float plot_at(Canvas &cv, const math::Vector &v,
                              const ::Pixel &c, float age, float alpha, float t)
    requires(!terminal_replaces)
  {
    return plot_at_prepared(cv, v, c, age, alpha, t);
  }

  /** @brief Plots a timed sample after world transforms.
   * @param cv Frame context.
   * @param v Transformed point.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction.
   * @return Projected column. */
  HS_HOT_INLINE float plot_transformed_at(Canvas &cv, const math::Vector &v,
                                          const ::Pixel &c, float age,
                                          float alpha, float t)
    requires(!terminal_replaces)
  {
    return plot_transformed_at_prepared(cv, v, c, age, alpha, t);
  }

  /** @brief Plots a timed projected sample.
   * @param cv Frame context.
   * @param p Projected point.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction.
   * @return Projected column. */
  HS_HOT_INLINE float plot_projected_at(Canvas &cv, math::PixelCoords p,
                                        const ::Pixel &c, float age,
                                        float alpha, float t)
    requires(!terminal_replaces)
  {
    return plot_projected_at_prepared(cv, p, c, age, alpha, t);
  }

  /** @brief Plots timed anti-alias taps in one owned column.
   * @param cv Frame context.
   * @param p Projected point.
   * @param column Destination column.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction. */
  HS_HOT_INLINE void plot_column_at(Canvas &cv, math::PixelCoords p, int column,
                                    const ::Pixel &c, float age, float alpha,
                                    float t)
    requires(column_taps_ready && !terminal_replaces)
  {
    plot_column_at_prepared(cv, p, column, c, age, alpha, t);
  }

private:
  /** @brief Carries an explicit fraction through world stages.
   * @param cv Target canvas.
   * @param v Source point.
   * @param c Source color.
   * @param age Age register.
   * @param alpha Source opacity.
   * @param t Frame fraction.
   * @return Projected column, or NaN when a world stage drops the sample. */
  HS_HOT_INLINE float plot_at_prepared(Canvas &cv, const math::Vector &v,
                                       const ::Pixel &c, float age, float alpha,
                                       float t) {
    if constexpr (Head::is_2d) {
      const auto p = math::vector_to_pixel<W, H>(v);
      plot_screen_at(cv, p.x, p.y, c, age, alpha, t);
      return p.x;
    } else {
      float landed = std::numeric_limits<float>::quiet_NaN();
      auto pass = [&](const math::Vector &nv, const ::Pixel &nc, float nage,
                      float nalpha) HS_HOT_INLINE {
        landed = next.plot_at_prepared(cv, nv, nc, nage, nalpha, t);
      };
      if constexpr (requires { Head::plot_at(cv, v, c, age, alpha, t, pass); })
        Head::plot_at(cv, v, c, age, alpha, t, pass);
      else {
        static_assert(Head::world_transform_is_identity,
                      "timed world transforms must supply plot_at");
        Head::plot(v, c, age, alpha, pass);
      }
      return landed;
    }
  }

  /** @brief Plots geometry whose world stages have already been evaluated.
   * @param cv Frame context.
   * @param v Transformed point.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction.
   * @return Projected column. */
  HS_HOT_INLINE float plot_transformed_at_prepared(Canvas &cv,
                                                   const math::Vector &v,
                                                   const ::Pixel &c, float age,
                                                   float alpha, float t) {
    if constexpr (Head::is_2d)
      return plot_at_prepared(cv, v, c, age, alpha, t);
    else
      return next.plot_transformed_at_prepared(cv, v, c, age, alpha, t);
  }

  /** @brief Emits a projected sample through screen stages.
   * @param cv Frame context.
   * @param p Projected column and row.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction.
   * @return Projected column. */
  HS_HOT_INLINE float plot_projected_at_prepared(Canvas &cv,
                                                 math::PixelCoords p,
                                                 const ::Pixel &c, float age,
                                                 float alpha, float t) {
    if constexpr (Head::is_2d) {
      plot_screen_at(cv, p.x, p.y, c, age, alpha, t);
      return p.x;
    } else {
      return next.plot_projected_at_prepared(cv, p, c, age, alpha, t);
    }
  }

  /** @brief Emits a timed sample's terminal splat out of line.
   * @param cv Frame context.
   * @param x,y Projected sample coordinates.
   * @param c,age,alpha Shading registers. */
  HS_O3_FN HS_NOINLINE_NOCLONE void
  plot_terminal_splat(Canvas &cv, float x, float y, const ::Pixel &c, float age,
                      float alpha) {
    Head::splat(next, cv, x, y, c, age, alpha);
  }

  /** @brief Continues a timed screen tap into the stages after Head. */
  struct ScreenPass {
    Next &next; /**< Stages after Head. */
    Canvas &cv; /**< Target canvas. */
    float t;    /**< Frame fraction. */
    /** @brief Forwards one tap.
     * @param x,y Tap coordinates.
     * @param c,age,alpha Shading registers. */
    HS_HOT_INLINE void operator()(float x, float y, const ::Pixel &c, float age,
                                  float alpha) const {
      next.plot_screen_at(cv, x, y, c, age, alpha, t);
    }

    /** @brief Forwards a tap with rounded, wrapped coordinates to the canvas.
     * @param x,y Pixel coordinates.
     * @param c,age,alpha Shading registers. */
    HS_HOT_INLINE void plot_rounded(int x, int y, const ::Pixel &c, float age,
                                    float alpha) const
      requires std::is_same_v<Next, Pipeline<W, H>>
    {
      if (cv.clip_contains_y(y) && cv.clip_contains_x(x))
        next.plot_in_bounds(cv, x, y, c, age, alpha);
    }
  };

  /** @brief Carries a fraction through screen stages to the splat taps.
   * @param cv Target canvas.
   * @param x Column coordinate.
   * @param y Row coordinate.
   * @param c Source color.
   * @param age Age register.
   * @param alpha Source opacity.
   * @param t Frame fraction.
   */
  HS_HOT_INLINE void plot_screen_at(Canvas &cv, float x, float y,
                                    const ::Pixel &c, float age, float alpha,
                                    float t) {
    static_assert(Head::is_2d);
    ScreenPass pass{next, cv, t};
    if constexpr (std::is_same_v<Next, Pipeline<W, H>> &&
                  requires { requires Head::has_boundary_splat; }) {
      if (Spacetime::SamplingSurface<W>::needs_boundary_splat(x))
        Head::plot_boundary_at(x, y, c, age, alpha, t, pass);
      else
        plot_terminal_splat(cv, x, y, c, age, alpha);
    } else if constexpr (requires {
                           Head::plot_at(x, y, c, age, alpha, t, pass);
                         })
      Head::plot_at(x, y, c, age, alpha, t, pass);
    else
      Head::plot(x, y, c, age, alpha, pass);
  }

  /** @brief Emits the anti-alias taps a projected sample lands in one column.
   * @param cv Frame context.
   * @param p Projected column and row.
   * @param column Wrapped destination column.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction carried to later screen stages. */
  HS_HOT_INLINE void plot_column_at_prepared(Canvas &cv, math::PixelCoords p,
                                             int column, const ::Pixel &c,
                                             float age, float alpha, float t)
    requires column_taps_ready
  {
    if constexpr (Head::is_2d) {
      ScreenPass pass{next, cv, t};
      Head::plot_owned_column(p.x, p.y, c, age, alpha, column, pass);
    } else {
      next.plot_column_at_prepared(cv, p, column, c, age, alpha, t);
    }
  }

public:
  /** @brief Evaluates world stages without projection or history recording.
   * @param cv Frame context.
   * @param v Source point.
   * @param t Frame fraction.
   * @return Transformed world point. */
  HS_HOT_INLINE math::Vector world_at(Canvas &cv, const math::Vector &v,
                                      float t) {
    if constexpr (Head::is_2d)
      return v;
    else if constexpr (requires { Head::at_time(cv, v, t); })
      return next.world_at(cv, Head::at_time(cv, v, t), t);
    else {
      static_assert(Head::world_transform_is_identity,
                    "timed world transforms must supply at_time");
      return next.world_at(cv, v, t);
    }
  }

  /** @brief Runs a timed source sample through the world stages and hands
   *         each point they emit, with its registers, to a continuation in
   *         place of the screen stages.
   * @tparam Cont Callable `(const math::Vector &, const ::Pixel &, float age,
   *         float alpha)`.
   * @param cv Frame context.
   * @param v Source point.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction.
   * @param record Whether history stages record the sample.
   * @param cont Receives each transformed point and its registers.
   * @details Replication stages emit their selected copy; history stages
   * pass the point unmoved. */
  template <typename Cont>
  HS_HOT_INLINE void world_sample_at(Canvas &cv, const math::Vector &v,
                                     const ::Pixel &c, float age, float alpha,
                                     float t, bool record, Cont &&cont) {
    if constexpr (Head::is_2d) {
      cont(v, c, age, alpha);
    } else {
      auto pass = [&](const math::Vector &nv, const ::Pixel &nc, float nage,
                      float nalpha) HS_HOT_INLINE {
        next.world_sample_at(cv, nv, nc, nage, nalpha, t, record, cont);
      };
      if constexpr (Head::has_history) {
        static_assert(Head::world_transform_is_identity,
                      "world history stages pass points unmoved");
        if constexpr (requires { Head::record_world_sample(v, age); })
          if (record)
            Head::record_world_sample(v, age);
        pass(v, c, age, alpha);
      } else if constexpr (requires {
                             Head::plot_at(cv, v, c, age, alpha, t, pass);
                           }) {
        Head::plot_at(cv, v, c, age, alpha, t, pass);
      } else {
        static_assert(Head::world_transform_is_identity,
                      "timed world transforms must supply plot_at");
        Head::plot(v, c, age, alpha, pass);
      }
    }
  }

  /** @brief Projects through world transforms without recording history.
   * @param cv Frame context.
   * @param v Source point.
   * @param t Frame fraction.
   * @return Column and row after the world stages. */
  HS_HOT_INLINE math::PixelCoords probe(Canvas &cv, const math::Vector &v,
                                        float t) {
    return math::vector_to_pixel<W, H>(world_at(cv, v, t));
  }

  /** @brief The world stages' poses by column time.
   * @param cv Frame context.
   * @return The table of the stage that keeps one, or null. */
  HS_HOT_INLINE const Spacetime::PoseTable *pose_table(const Canvas &cv) {
    if constexpr (requires { Head::pose_table(cv); })
      return Head::pose_table(cv);
    else
      return next.pose_table(cv);
  }

  /** @brief Sum of the motion bounds of the stages that define `sweep_arc()`;
   * a stage without one contributes nothing.
   * @return Angular bound in radians. */
  HS_HOT_FLASH_MEMBER float sweep_arc() const {
    float bound = next.sweep_arc();
    if constexpr (requires { Head::sweep_arc(); })
      bound += Head::sweep_arc();
    return bound;
  }

  /** @brief Records a timed sample before projection and anti-aliasing.
   * @param cv Frame context.
   * @param v Source-space sample.
   * @param age Incoming sample age.
   * @param t Frame fraction. */
  HS_HOT_INLINE void record_world_sample(Canvas &cv, const math::Vector &v,
                                         float age, float t) {
    if constexpr (!Head::is_2d) {
      if constexpr (requires { Head::record_world_sample(v, age); })
        Head::record_world_sample(v, age);
      if constexpr (Next::any_3d_history) {
        if constexpr (requires { Head::at_time(cv, v, t); })
          next.record_world_sample(cv, Head::at_time(cv, v, t), age, t);
        else
          next.record_world_sample(cv, v, age, t);
      }
    }
  }

  /// Whether Head draws its spatial copies one selected copy at a time.
  static constexpr bool head_selects_copies = requires(Head &stage, int copy) {
    stage.select_copy(copy);
    stage.copy_count();
  };

  /** @brief Number of spatial copies in the remaining stages.
   * @return Product of the copy counts of stages that select copies. */
  int copy_count() const {
    if constexpr (head_selects_copies)
      return Filter::copy_count_product(Head::copy_count(), next.copy_count());
    else
      return next.copy_count();
  }

  /** @brief Selects a fixed copy in each world replication stage.
   * @param copy Flattened copy index. */
  void select_copy(int copy) {
    if constexpr (head_selects_copies) {
      const int count = Head::copy_count();
      Head::select_copy(copy % count);
      next.select_copy(copy / count);
    } else {
      if constexpr (requires { Head::select_copy(copy); })
        Head::select_copy(copy);
      next.select_copy(copy);
    }
  }

  /** @brief Culls endpoint geometry against a motion-padded predicate.
   * @param a,b Edge endpoints.
   * @param pb Optional planar basis.
   * @param pred Motion-padded visibility predicate.
   * @return Whether the transformed edge can reach the cull region. */
  template <typename Pred>
  HS_HOT_FLASH_MEMBER bool
  could_intersect_timed_clip(const math::Vector &a, const math::Vector &b,
                             const math::Basis *pb, Pred &&pred) const {
    auto forward = [&](const math::Vector &ea, const math::Vector &eb,
                       const math::Basis *basis) HS_HOT_INLINE {
      return next.could_intersect_timed_clip(ea, eb, basis, pred);
    };
    if constexpr (requires { Head::cull_edge_timed(a, b, pb, forward); })
      return Head::cull_edge_timed(a, b, pb, forward);
    else if constexpr (Filter::has_cull_edge<Head>)
      return Head::cull_edge(a, b, pb, forward);
    else if constexpr (Head::world_transform_is_identity)
      return forward(a, b, pb);
    else
      return true;
  }

private:
  /**
   * @brief Routes a float-coordinate 2D plot through Head, else converts to 3D.
   * @param cv Target canvas.
   * @param x Column coordinate in pixels.
   * @param y Row coordinate in pixels.
   * @param c Source color.
   * @param age Temporal age channel (frames).
   * @param alpha Blend alpha in [0, 1].
   * @details If Head is 2D it processes directly; otherwise the point is lifted
   * to a world vector and dispatched to the 3D path.
   */
  void plot_prepared(Canvas &cv, float x, float y, const ::Pixel &c, float age,
                     float alpha) {
    if constexpr (Head::is_2d) {
      Head::plot(
          x, y, c, age, alpha,
          [&](float nx, float ny, const ::Pixel &nc, float nage, float nalpha) {
            next.plot_prepared(cv, nx, ny, nc, nage, nalpha);
          });
    } else {
      math::Vector v = math::pixel_to_vector<W, H>(x, y);
      plot_prepared(cv, v, c, age, alpha);
    }
  }

  /**
   * @brief Integer-coordinate 2D plot overload; forwards to the float path.
   * @param cv Target canvas.
   * @param x Column coordinate in pixels.
   * @param y Row coordinate in pixels.
   * @param c Source color.
   * @param age Temporal age channel (frames).
   * @param alpha Blend alpha in [0, 1].
   */
  void plot_prepared(Canvas &cv, int x, int y, const ::Pixel &c, float age,
                     float alpha) {
    plot_prepared(cv, static_cast<float>(x), static_cast<float>(y), c, age,
                  alpha);
  }

  /**
   * @brief Routes a 3D plot through Head, else projects to 2D.
   * @param cv Target canvas.
   * @param v World-space point on the unit sphere.
   * @param c Source color.
   * @param age Temporal age channel (frames).
   * @param alpha Blend alpha in [0, 1].
   * @details If Head is 3D it processes directly; otherwise the point is
   * projected to screen space and dispatched to the 2D path.
   */
  void plot_prepared(Canvas &cv, const math::Vector &v, const ::Pixel &c,
                     float age, float alpha) {
    if constexpr (!Head::is_2d) {
      Head::plot(
          v, c, age, alpha,
          [&](const math::Vector &nv, const ::Pixel &nc, float nage,
              float nalpha) { next.plot_prepared(cv, nv, nc, nage, nalpha); });
    } else {
      auto p = math::vector_to_pixel<W, H>(v);
      plot_prepared(cv, p.x, p.y, c, age, alpha);
    }
  }

public:
  /**
   * @brief Clip-cull: routes the edge through Head's world transform, then Tail.
   * @tparam Pred Predicate `bool(const Vector&, const Vector&, const Basis*)`.
   * @details A stage's cull_edge re-emits the edge under each transform it
   *          applies at plot() time; identity stages forward unchanged and a
   *          moving stage without cull_edge returns true. Returns true once any
   *          transformed copy could intersect the band.
   * @param a Edge start, unit world position.
   * @param b Edge end, unit world position.
   * @param planar_basis Basis of a planar edge, or null for a geodesic.
   * @param pred Clip-band test.
   * @return True when any transformed copy could intersect the band.
   */
  template <typename Pred>
  bool could_intersect_clip(const math::Vector &a, const math::Vector &b,
                            const math::Basis *planar_basis,
                            Pred &&pred) const {
    auto forward = [&](const math::Vector &fa, const math::Vector &fb,
                       const math::Basis *fpb) {
      return next.could_intersect_clip(fa, fb, fpb, pred);
    };
    if constexpr (Filter::has_cull_edge<Head>)
      return Head::cull_edge(a, b, planar_basis, forward);
    else if constexpr (!Head::world_transform_is_identity)
      return true;
    else
      return forward(a, b, planar_basis);
  }

  /** @brief Visits world poses used to space the still raster's samples.
   * @param a,b Source position and tangent.
   * @param pb Optional source basis.
   * @param pred Sampling-pose visitor.
   * @return The visitor's combined verdict. */
  template <typename Pred>
  bool sampling_edge(const math::Vector &a, const math::Vector &b,
                     const math::Basis *pb, Pred &&pred) const {
    auto forward = [&](const math::Vector &fa, const math::Vector &fb,
                       const math::Basis *fpb) {
      return next.sampling_edge(fa, fb, fpb, pred);
    };
    if constexpr (requires { Head::sampling_edge(a, b, pb, forward); })
      return Head::sampling_edge(a, b, pb, forward);
    else if constexpr (Filter::has_cull_edge<Head>)
      return Head::cull_edge(a, b, pb, forward);
    else if constexpr (!Head::world_transform_is_identity)
      return true;
    else
      return forward(a, b, pb);
  }

  static_assert(Head::is_terminal == Head::terminal_replaces,
                "a stage declares both is_terminal and terminal_replaces, or "
                "neither");

  static_assert(
      !Head::is_pipeline,
      "Not a filter stage: this type is a whole pipeline (a nested Pipeline, or "
      "a direct sink such as Screen::DirectAntiAliasSink) — it writes the "
      "Canvas itself and takes no downstream `pass` callback. Use it on its "
      "own, or list the stage it replaces (Screen::AntiAlias).");

  static_assert(
      Head::world_transform_is_identity || Filter::has_cull_edge<Head> ||
          Head::crosses_segments,
      "A World stage that moves geometry must let the clip cull follow it, or "
      "the rasterizer culls edges by their SOURCE latitude and drops the ones "
      "the transform moves into a segment band. Override cull_edge() to "
      "re-emit the edge under the transform (World::Orient), or set "
      "crosses_segments = true so the effect renders the full canvas "
      "(World::Mobius). A stage that only masks or recolors declares "
      "world_transform_is_identity = true.");

  static_assert(
      !Head::has_history || Head::is_2d ||
          requires(Head h, const WorldTrailRef &w, Filter::PassFn3D p) {
            h.flush(w, 1.0f, p);
          },
      "3D history filter must define "
      "flush(const WorldTrailRef&, float, PassFn3D)");
  static_assert(
      !Head::has_history || !Head::is_2d || Head::is_terminal ||
          requires(Head h, Canvas &cv, const ScreenTrailRef &s,
                   Filter::PassFn2D p) { h.flush(cv, s, 1.0f, p); },
      "2D history filter must define "
      "flush(Canvas&, const ScreenTrailRef&, float, PassFn2D)");
  static_assert(
      !Head::is_terminal || requires(Head h, Canvas &cv) { h.flush(cv, 1.0f); },
      "terminal filter must define flush(Canvas&, float)");

  static_assert(
      !Head::is_terminal || sizeof...(Tail) == 0,
      "A terminal filter (e.g. Pixel::Feedback) writes the Canvas directly and "
      "ignores downstream filters — it must be the last stage in the Pipeline.");

  static_assert(
      Head::domain_rank <= Next::domain_rank,
      "Filter ordering: filter domains must be non-decreasing (World, then "
      "Screen, then Pixel) — World filters operate before screen projection. "
      "Reorder so every World::* stage comes first and every Pixel::* stage "
      "follows the Screen::* stages.");

  static_assert(
      !Head::emits_pixel_centers || (... && !Tail::requires_subpixel_input),
      "Filter ordering: a screen stage that rounds its taps to pixel centers "
      "(Screen::Blur) must not precede one that reads the sub-pixel fraction "
      "(Screen::AntiAlias) — the rounding makes that stage an exact identity. "
      "Reorder so the sub-pixel stage runs first.");

  /**
   * @brief Flushes every 2D history stage in the pipeline.
   * @param cv Target canvas.
   * @param trailFn Callback producing trail color/alpha per screen point.
   * @param alpha Global blend alpha in [0, 1].
   */
  void flush(Canvas &cv, const ScreenTrailRef &trailFn, float alpha)
    requires(!terminal_replaces)
  {
    flush_history(cv, trailFn, alpha);
  }

  /**
   * @brief Flushes every 3D history stage in the pipeline.
   * @param cv Target canvas.
   * @param trailFn Callback producing trail color/alpha per world point.
   * @param alpha Global blend alpha in [0, 1].
   */
  void flush(Canvas &cv, const WorldTrailRef &trailFn, float alpha)
    requires(!terminal_replaces)
  {
    flush_history(cv, trailFn, alpha);
  }

  /**
   * @brief Flushes both history domains of a pipeline that carries each.
   * @param cv Target canvas.
   * @param worldFn Callback producing trail color/alpha per world point.
   * @param screenFn Callback producing trail color/alpha per screen point.
   * @param alpha Global blend alpha in [0, 1].
   */
  void flush(Canvas &cv, const WorldTrailRef &worldFn,
             const ScreenTrailRef &screenFn, float alpha)
    requires(!terminal_replaces)
  {
    flush_history(cv, worldFn, screenFn, alpha);
  }

  /**
   * @brief Flushes a replacing terminal and returns the plot-capable frame.
   * @param cv Target canvas.
   * @param alpha Global blend alpha in [0, 1].
   * @return State through which this frame's plot calls are made.
   */
  PreparedTerminalFrame<Pipeline> &begin_frame(Canvas &cv, float alpha)
    requires(terminal_replaces)
  {
    flush_stages(cv, alpha);
    return *this;
  }

  /**
   * @brief Flushes a replacing terminal short of the columns that read the
   *        frame being drawn, and returns the plot-capable frame.
   * @param cv Target canvas.
   * @param alpha Global blend alpha in [0, 1].
   * @return State through which this frame's plot calls are made.
   * @details The split frame contract, for any replacing terminal:
   * begin_split_frame() composites every pixel from the previous frames,
   * holding each pixel whose source lies past its arm's forward cut with the
   * part of its composite those frames supply; the frame's plots follow, and
   * taps landing on a held pixel blend over it while its coverage tracks their
   * transmittance; finish_frame() then adds the rest of each held pixel's
   * composite beneath that coverage, reading its source from the frame as
   * plotted, `1 + (x - s) / (W / 2)` frames before its target. A frame no
   * pixel of which reads past a cut composites whole, as begin_frame() does;
   * a begin_frame() flush reads such a source from the previous frame, a
   * frame older.
   */
  PreparedTerminalFrame<Pipeline> &begin_split_frame(Canvas &cv, float alpha)
    requires(terminal_replaces)
  {
    split_stages(cv, alpha);
    return *this;
  }

  /**
   * @brief Completes a split frame's held pixels from the frame as plotted,
   *        beneath the taps that landed on them.
   * @param cv Target canvas, the one begin_split_frame() flushed.
   * @details Must follow the frame's last plot call.
   */
  void finish_frame(Canvas &cv)
    requires(terminal_replaces)
  {
    finish_stages(cv);
  }

private:
  /**
   * @brief Flushes every 2D trail stage.
   * @param cv Target canvas.
   * @param trailFn Callback producing trail color/alpha per screen point.
   * @param alpha Global blend alpha in [0, 1].
   */
  void flush_history(Canvas &cv, const ScreenTrailRef &trailFn, float alpha) {
    static_assert(
        any_2d_trails,
        "Wrong flush() domain: this Pipeline has no 2D history stage, so the "
        "ScreenTrailRef overload emits nothing. Aging happens inside flush() — "
        "a 3D history stage (World::Trails) left unflushed fills its flat "
        "buffer to capacity and never decays. Pass a WorldTrailRef instead.");
    static_assert(
        !any_3d_history,
        "Incomplete flush(): this Pipeline also carries a 3D history stage "
        "(World::Trails) that this overload leaves unflushed, so its flat "
        "buffer fills to capacity and never decays. Pass both callbacks: "
        "flush(cv, worldTrailFn, screenTrailFn, alpha).");
    flush_stages(cv, trailFn, alpha);
  }

  /**
   * @brief Flushes every 3D history stage.
   * @param cv Target canvas.
   * @param trailFn Callback producing trail color/alpha per world point.
   * @param alpha Global blend alpha in [0, 1].
   */
  void flush_history(Canvas &cv, const WorldTrailRef &trailFn, float alpha) {
    static_assert(
        any_3d_history,
        "Wrong flush() domain: this Pipeline has no 3D history stage, so the "
        "WorldTrailRef overload emits nothing. Aging happens inside flush() — "
        "a Screen::Trails stage left unflushed "
        "never decays. Pass a ScreenTrailRef instead.");
    static_assert(
        !any_2d_trails,
        "Incomplete flush(): this Pipeline also carries a 2D trail stage "
        "(Screen::Trails) that this overload leaves "
        "unflushed, so it never decays. Pass both callbacks: "
        "flush(cv, worldTrailFn, screenTrailFn, alpha).");
    flush_stages(cv, trailFn, alpha);
  }

  /**
   * @brief Flushes both history domains.
   * @param cv Target canvas.
   * @param worldFn Callback producing trail color/alpha per world point.
   * @param screenFn Callback producing trail color/alpha per screen point.
   * @param alpha Global blend alpha in [0, 1].
   * @details The 3D pass runs first: World stages precede Screen stages, so its
   * re-emissions reach the 2D history stage before that stage emits and ages.
   */
  void flush_history(Canvas &cv, const WorldTrailRef &worldFn,
                     const ScreenTrailRef &screenFn, float alpha) {
    static_assert(
        any_3d_history && any_2d_trails,
        "Wrong flush() domain: this Pipeline carries history in only one "
        "domain, so one of these callbacks emits nothing. Pass the single "
        "callback that domain needs.");
    flush_stages(cv, worldFn, alpha);
    flush_stages(cv, screenFn, alpha);
  }

  /**
   * @brief Flushes 2D history for this stage, then recurses into the Tail.
   * @param cv Target canvas.
   * @param trailFn Callback producing trail color/alpha per screen point.
   * @param alpha Global blend alpha in [0, 1].
   * @details Only a 2D history-bearing Head emits; other Heads pass through.
   * Skips flush()'s domain asserts, so a Tail may carry no history.
   */
  void flush_stages(Canvas &cv, const ScreenTrailRef &trailFn, float alpha) {
    if constexpr (Head::has_history && Head::is_2d && !Head::is_terminal) {
      Head::flush(
          cv, trailFn, alpha,
          [&](float nx, float ny, const ::Pixel &nc, float nage, float nalpha) {
            next.plot_prepared(cv, nx, ny, nc, nage, nalpha);
          });
    }
    next.flush_stages(cv, trailFn, alpha);
  }

  /**
   * @brief Flushes a terminal stage, then recurses into the Tail.
   * @param cv Target canvas.
   * @param alpha Global blend alpha in [0, 1].
   */
  void flush_stages(Canvas &cv, float alpha) {
    if constexpr (Head::is_terminal) {
      Head::flush(cv, alpha);
    }
    next.flush_stages(cv, alpha);
  }

  /**
   * @brief Flushes a terminal stage for a split frame, then recurses into
   *        the Tail.
   * @param cv Target canvas.
   * @param alpha Global blend alpha in [0, 1].
   */
  void split_stages(Canvas &cv, float alpha) {
    if constexpr (Head::is_terminal)
      Head::flush_split(cv, alpha);
    next.split_stages(cv, alpha);
  }

  /**
   * @brief Finishes a terminal stage's split frame, then recurses into the
   *        Tail.
   * @param cv Target canvas.
   */
  void finish_stages(Canvas &cv) {
    if constexpr (Head::is_terminal)
      Head::finish(cv);
    next.finish_stages(cv);
  }

  /**
   * @brief Flushes 3D history for this stage, then recurses into the Tail.
   * @param cv Target canvas.
   * @param trailFn Callback producing trail color/alpha per world point.
   * @param alpha Global blend alpha in [0, 1].
   * @details Only a 3D history-bearing Head emits; other Heads pass through.
   * An `emits_nonunit_world` Head's re-emissions are renormalized when a later
   * stage requires unit input.
   */
  void flush_stages(Canvas &cv, const WorldTrailRef &trailFn, float alpha) {
    if constexpr (Head::has_history) {
      if constexpr (!Head::is_2d) {
        Head::flush(trailFn, alpha,
                    [&](const math::Vector &nv, const ::Pixel &nc, float nage,
                        float nalpha) {
                      if constexpr (Head::emits_nonunit_world &&
                                    Next::requires_unit_world_input)
                        next.plot_prepared(cv, nv.normalized(), nc, nage,
                                           nalpha);
                      else
                        next.plot_prepared(cv, nv, nc, nage, nalpha);
                    });
      }
    }
    next.flush_stages(cv, trailFn, alpha);
  }
};

namespace Filter {
namespace detail {
/// Whether P is a replacing pipeline's prepared frame.
template <typename P> inline constexpr bool IS_PREPARED_FRAME = false;
/// Matches every prepared frame.
template <typename Owner>
inline constexpr bool IS_PREPARED_FRAME<PreparedTerminalFrame<Owner>> = true;
} // namespace detail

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
} // namespace Filter
