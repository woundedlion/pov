/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/engine/concepts.h"
#include "core/memory.h"
#include "core/render/canvas.h"
#include "core/render/pipeline_ref.h"
#include "core/render/filter/screen_anti_alias.h"
#include "core/render/spacetime/pose_table.h"
#include <limits>

/** @file column_pipeline.h
 * @brief Pipeline views and world poses for the column-time walks. */

namespace Plot {

/** @brief The stages of a pipeline after its world stages.
 * @tparam PipelineT Pipeline or screen sink.
 * @param pipeline Rendering pipeline.
 * @return The suffix whose first stage runs in screen space, or @p pipeline
 *         when it has no world stage. */
template <typename PipelineT>
HS_HOT_INLINE auto &screen_stages(PipelineT &pipeline) {
  if constexpr (requires {
                  requires !PipelineT::is_2d;
                  pipeline.next;
                })
    return screen_stages(pipeline.next);
  else if constexpr (requires {
                       requires !PipelineT::is_2d;
                       pipeline.next_frame();
                     })
    return screen_stages(pipeline.next_frame());
  else
    return pipeline;
}

/** @brief Column-walk view of a pipeline whose first screen stage does not
 *         anti-alias: samples splat through Filter::Screen::AntiAlias and
 *         their taps enter the pipeline's screen stages.
 * @tparam W,H Canvas dimensions.
 * @tparam PipelineT Wrapped pipeline.
 * @details Equivalent to the pipeline with an AntiAlias stage ahead of its
 * first screen stage. The view borrows the pipeline. */
template <int W, int H, typename PipelineT> class ColumnSplatSink {
  using Splat = Filter::Screen::AntiAlias<W, H>;

  PipelineT &pipeline;
  Splat splat;

  /** @brief Hands one tap to the wrapped pipeline's screen stages. */
  struct TapPass {
    PipelineT &pipeline; ///< Wrapped pipeline.
    Canvas &cv;          ///< Frame context.
    float t;             ///< Frame fraction.
    /** @brief Plots one tap.
     * @param x,y Tap pixel.
     * @param c,age,alpha Tap registers. */
    HS_HOT_INLINE void operator()(float x, float y, const Pixel &c, float age,
                                  float alpha) const {
      pipeline.plot_projected_at(cv, {x, y}, c, age, alpha, t);
    }
  };

public:
  /// Screen-space view marker.
  static constexpr bool is_2d = PipelineT::is_2d;
  /// Not a cached-base sink.
  static constexpr bool direct_raster_path = false;
  /// The view splats column taps.
  static constexpr bool column_taps_ready = true;
  /// The wrapped pipeline's world stages.
  static constexpr bool has_world_stage = PipelineT::has_world_stage;
  /// The wrapped pipeline's pose-table trait.
  static constexpr bool table_world_stages = PipelineT::table_world_stages;
  /// The wrapped pipeline's world identity.
  static constexpr bool world_transform_is_identity =
      PipelineT::world_transform_is_identity;
  /// The wrapped pipeline's frame motion.
  static constexpr bool has_temporal_motion = PipelineT::has_temporal_motion;
  /// The wrapped pipeline's rigidity.
  static constexpr bool rigid_world_stages = PipelineT::rigid_world_stages;
  /// The wrapped pipeline's world history.
  static constexpr bool any_3d_history = PipelineT::any_3d_history;
  /// The wrapped pipeline's screen history.
  static constexpr bool any_2d_history = PipelineT::any_2d_history;
  /// The wrapped pipeline's out-of-band reads.
  static constexpr bool any_reads_outside_band =
      PipelineT::any_reads_outside_band;
  /// The wrapped pipeline's band crossings.
  static constexpr bool any_crosses_segments = PipelineT::any_crosses_segments;
  /// Splat reach added to the wrapped pipeline's displacement, in pixels.
  static constexpr int total_segment_margin =
      PipelineT::total_segment_margin + Splat::segment_margin;

  /** @brief Borrows a pipeline.
   * @param pipeline Pipeline that outlives the view. */
  explicit ColumnSplatSink(PipelineT &pipeline) : pipeline(pipeline) {}

  /** @brief Splats a sample at pixel coordinates.
   * @param cv Frame context.
   * @param x,y Sample coordinates.
   * @param c,age,alpha Sample registers. */
  void plot(Canvas &cv, float x, float y, const Pixel &c, float age,
            float alpha) {
    splat.plot(x, y, c, age, alpha,
               [&](float tx, float ty, const Pixel &tc, float tage,
                   float talpha) HS_HOT_INLINE {
                 pipeline.plot(cv, static_cast<int>(tx), static_cast<int>(ty),
                               tc, tage, talpha);
               });
  }

  /** @brief Plots one pixel.
   * @param cv Frame context.
   * @param x,y Pixel.
   * @param c,age,alpha Sample registers. */
  void plot(Canvas &cv, int x, int y, const Pixel &c, float age, float alpha) {
    pipeline.plot(cv, x, y, c, age, alpha);
  }

  /** @brief Splats a world point at the frame end.
   * @param cv Frame context.
   * @param v Source point.
   * @param c,age,alpha Sample registers. */
  void plot(Canvas &cv, const math::Vector &v, const Pixel &c, float age,
            float alpha) {
    plot_at(cv, v, c, age, alpha, 1.0f);
  }

  /** @brief Splats a source point through the world stages at a time.
   * @param cv Frame context.
   * @param v Source point.
   * @param c,age,alpha Sample registers.
   * @param t Frame fraction.
   * @return Projected column, or NaN when a world stage drops the sample. */
  float plot_at(Canvas &cv, const math::Vector &v, const Pixel &c, float age,
                float alpha, float t) {
    float landed = std::numeric_limits<float>::quiet_NaN();
    world_sample_at(cv, v, c, age, alpha, t, true,
                    [&](const math::Vector &point, const Pixel &color,
                        float point_age, float opacity) {
                      landed = plot_transformed_at(cv, point, color, point_age,
                                                   opacity, t);
                    });
    return landed;
  }

  /** @brief Splats a point the world stages have moved.
   * @param cv Frame context.
   * @param v Transformed point.
   * @param c,age,alpha Sample registers.
   * @param t Frame fraction.
   * @return Projected column. */
  float plot_transformed_at(Canvas &cv, const math::Vector &v, const Pixel &c,
                            float age, float alpha, float t) {
    return plot_projected_at(cv, math::vector_to_pixel<W, H>(v), c, age, alpha,
                             t);
  }

  /** @brief Splats a projected sample with arm-pass tap ownership.
   * @param cv Frame context.
   * @param p Projected column and row.
   * @param c,age,alpha Sample registers.
   * @param t Frame fraction.
   * @return Projected column. */
  HS_HOT_INLINE float plot_projected_at(Canvas &cv, math::PixelCoords p,
                                        const Pixel &c, float age, float alpha,
                                        float t) {
    splat.plot_at(p.x, p.y, c, age, alpha, t, TapPass{pipeline, cv, t});
    return p.x;
  }

  /** @brief Emits a projected sample's taps in one column.
   * @param cv Frame context.
   * @param p Projected column and row.
   * @param column Wrapped destination column.
   * @param c,age,alpha Sample registers.
   * @param t Frame fraction. */
  HS_HOT_INLINE void plot_column_at(Canvas &cv, math::PixelCoords p, int column,
                                    const Pixel &c, float age, float alpha,
                                    float t) {
    TapPass pass{pipeline, cv, t};
    Splat::column_taps(p.x, p.y, c, age, alpha, column, pass);
  }

  /** @brief Evaluates the wrapped world stages.
   * @param cv Frame context.
   * @param v Source point.
   * @param t Frame fraction.
   * @return Transformed point. */
  math::Vector world_at(Canvas &cv, const math::Vector &v, float t) {
    return pipeline.world_at(cv, v, t);
  }

  /** @brief Runs a timed source sample through the wrapped world stages.
   * @tparam Cont Callable `(const math::Vector &, const Pixel &, float age,
   *         float alpha)`.
   * @param cv Frame context.
   * @param v Source point.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction.
   * @param record Whether history stages record the sample.
   * @param cont Receives each transformed point and its registers. */
  template <typename Cont>
  void world_sample_at(Canvas &cv, const math::Vector &v, const Pixel &c,
                       float age, float alpha, float t, bool record,
                       Cont &&cont) {
    pipeline.world_sample_at(cv, v, c, age, alpha, t, record,
                             std::forward<Cont>(cont));
  }

  /** @brief Projects through the wrapped world stages.
   * @param cv Frame context.
   * @param v Source point.
   * @param t Frame fraction.
   * @return Column and row. */
  math::PixelCoords probe(Canvas &cv, const math::Vector &v, float t) {
    return pipeline.probe(cv, v, t);
  }

  /** @brief Records a source sample in the wrapped world history.
   * @param cv Frame context.
   * @param v Source point.
   * @param age Sample age.
   * @param t Frame fraction. */
  void record_world_sample(Canvas &cv, const math::Vector &v, float age,
                           float t) {
    pipeline.record_world_sample(cv, v, age, t);
  }

  /** @brief The wrapped world stages' frame motion bound.
   * @return Radians. */
  float sweep_arc() const { return pipeline.sweep_arc(); }

  /** @brief The wrapped world stages' poses by column time.
   * @param cv Frame context.
   * @return The pose table, or null. */
  const Spacetime::PoseTable *pose_table(const Canvas &cv) {
    return pipeline.pose_table(cv);
  }

  /** @brief The wrapped pipeline's spatial copy count.
   * @return Copy count. */
  int copy_count() const { return pipeline.copy_count(); }

  /** @brief Selects one wrapped spatial copy.
   * @param copy Flattened copy index. */
  void select_copy(int copy) { pipeline.select_copy(copy); }

  /** @brief Clip-cull query through the wrapped pipeline.
   * @param a,b Edge endpoints.
   * @param pb Optional planar basis.
   * @param pred Clip-band test.
   * @return Whether the edge can reach the clip. */
  template <typename Pred>
  bool could_intersect_clip(const math::Vector &a, const math::Vector &b,
                            const math::Basis *pb, Pred &&pred) const {
    return pipeline_could_intersect_clip(pipeline, a, b, pb,
                                         std::forward<Pred>(pred));
  }
};

/** @brief Whether every world stage of a pipeline moves geometry as a
 *         rotation: rigid stages, and history stages that pass points unmoved.
 * @tparam PipelineT Pipeline or screen sink. */
template <typename PipelineT>
inline constexpr bool POSE_WORLD_STAGES = PipelineT::rigid_world_stages;

/** @brief POSE_WORLD_STAGES of a pipeline's stage list.
 * @tparam W,H Canvas dimensions.
 * @tparam Head,Tail Stages. */
template <int W, int H, typename Head, typename... Tail>
inline constexpr bool POSE_WORLD_STAGES<Pipeline<W, H, Head, Tail...>> =
    Head::is_2d ||
    ((Head::rigid_world_transform ||
      (Head::has_history && Head::world_transform_is_identity)) &&
     POSE_WORLD_STAGES<Pipeline<W, H, Tail...>>);

/** @brief Pose stage classification of a prepared terminal's owner.
 * @tparam PipelineT Owning pipeline. */
template <typename PipelineT>
inline constexpr bool POSE_WORLD_STAGES<PreparedTerminalFrame<PipelineT>> =
    POSE_WORLD_STAGES<PipelineT>;

/** @brief POSE_WORLD_STAGES of a column-walk view's wrapped pipeline.
 * @tparam W,H Canvas dimensions.
 * @tparam PipelineT Wrapped pipeline. */
template <int W, int H, typename PipelineT>
inline constexpr bool POSE_WORLD_STAGES<ColumnSplatSink<W, H, PipelineT>> =
    POSE_WORLD_STAGES<PipelineT>;

/** @brief The column-walk poses of a pipeline's selected copy.
 * @tparam W Canvas width.
 * @tparam PipelineT Pipeline satisfying POSE_WORLD_STAGES.
 * @param pipeline Pipeline with its copy selected.
 * @param canvas Frame context.
 * @param prior Poses applied ahead of the pipeline, or null.
 * @param arena Storage for a composed table, reclaimed by the caller.
 * @return @p prior when no world stage moves points; the pipeline's own table
 *         when one stage keeps it and @p prior is null; otherwise the world
 *         stages composed after @p prior at each column time.
 * @details A composed entry holds the images of the axes under the world
 * stages at its time, so it is exact for rotations. */
template <int W, typename PipelineT>
HS_FLASH_INLINE const Spacetime::PoseTable *
column_world_poses(PipelineT &pipeline, Canvas &canvas,
                   const Spacetime::PoseTable *prior, Arena &arena) {
  if constexpr (!PipelineT::has_world_stage ||
                PipelineT::world_transform_is_identity) {
    return prior;
  } else {
    static_assert(POSE_WORLD_STAGES<PipelineT>,
                  "column poses evaluate world stages as rotations");
    if constexpr (PipelineT::table_world_stages)
      if (!prior)
        return pipeline.pose_table(canvas);
    auto *poses = arena.make<Spacetime::PoseTable>();
    poses->bind(arena, W);
    poses->build_from([&](int index, float t) HS_HOT_INLINE {
      const math::RotationMatrix before =
          prior ? prior->at(index) : math::RotationMatrix();
      const math::Vector x =
          pipeline.world_at(canvas, before.apply(math::X_AXIS), t);
      const math::Vector y =
          pipeline.world_at(canvas, before.apply(math::Y_AXIS), t);
      const math::Vector z =
          pipeline.world_at(canvas, before.apply(math::Z_AXIS), t);
      math::RotationMatrix pose;
      pose.r0 = {x.x, y.x, z.x};
      pose.r1 = {x.y, y.y, z.y};
      pose.r2 = {x.z, y.z, z.z};
      return pose;
    });
    return poses;
  }
}

} // namespace Plot
