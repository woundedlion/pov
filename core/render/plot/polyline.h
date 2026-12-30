/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/**
 * @file polyline.h
 * @brief Plot::Polyline: shared frame-time and column-time polyline strokes.
 */

#include <cstddef>
#include <cstdint>
#include <span>
#include <type_traits>

#include "core/engine/concepts.h"
#include "core/math/geometry.h"
#include "core/math/pixel_mapping.h"
#include "core/memory.h"
#include "core/platform/attributes.h"
#include "core/render/canvas.h"
#include "core/render/plot/column_chain.h"
#include "core/render/plot/column_walk.h"
#include "core/render/plot/cull.h"
#include "core/render/plot/raster.h"
#include "core/render/shading.h"

namespace Plot {

/** @brief Tallies a Cartesian trail-gate outcome in the plot profile.
 *  @param result Gate outcome. */
static inline void
count_cartesian_trail_gate_result(CartesianTrailGateResult result) {
  if (result == CartesianTrailGateResult::LATITUDE_REJECT)
    HS_PLOT_RENDER_COUNT(cartesian_latitude_rejects);
  else if (result == CartesianTrailGateResult::MERIDIAN_REJECT)
    HS_PLOT_RENDER_COUNT(cartesian_meridian_rejects);
  else
    HS_PLOT_RENDER_COUNT(cartesian_fallbacks);
}

/** @brief Tallies a trail edge as one-dot or long in the plot profile.
 *  @param one_dot Whether the edge fits one dot. */
static inline void count_trail_edge_class(bool one_dot) {
  if (one_dot)
    HS_PLOT_RENDER_COUNT(one_dot_edges);
  else
    HS_PLOT_RENDER_COUNT(long_edges);
}

/** @brief Tallies an exact-gate fallback in the plot profile. */
static inline void count_trail_exact_gate_fallback() {
  HS_PLOT_RENDER_COUNT(exact_gate_fallbacks);
}

/**
 * @brief Shared open-polyline stroke with frame-time and static-source
 *        column-time halves.
 */
struct Polyline {
  /**
   * @brief Classifies a polyline's visible edges and shared projections.
   * @pre @p trail holds at least two points.
   * @details The caller holds a `scratch_arena_a` scope per polyline.
   * Storage for @p vis and @p projections lasts until that scope closes.
   * @tparam W,H Raster dimensions.
   * @tparam HoistableCull True when the pipeline has no world cull stage,
   *                       so trail positions are gated directly.
   * @tparam PipelineT Plotting sink type.
   * @param pipeline Plotting sink.
   * @param canvas Destination canvas and active clip.
   * @param cartesian_clip Hoisted Cartesian admission bounds.
   * @param trail Position-shaded trail vertices.
   * @param vis Receives per-edge visibility flags.
   * @param projections Receives shared per-vertex projections.
   * @return True when at least one edge is visible.
   */
  template <int W, int H, bool HoistableCull, typename PipelineT>
  static HS_HOT_INLINE bool prepare_trail_visibility(
      PipelineT &pipeline, Canvas &canvas,
      const CartesianQuadrantClip &cartesian_clip, const Fragments &trail,
      std::span<const uint8_t> &vis, PointProjections &projections) {
    const auto &cr = canvas.clip();
    const ClipRegion::XClip &xc = canvas.render_x_clip();

    HS_PROFILE(plot_ps_gate);
    const size_t edges = trail.size() - 1;
    auto *bits = scratch_arena_a.allocate_n<uint8_t>(edges);
    bool any = false;
    if constexpr (HoistableCull) {
      CartesianTrailGateResult cartesian_result;
      {
        HS_PROFILE(plot_ps_cartesian_gate);
        cartesian_result = cartesian_quadrant_trail_gate(cartesian_clip, trail);
      }
      count_cartesian_trail_gate_result(cartesian_result);
      if (cartesian_result != CartesianTrailGateResult::EXACT_FALLBACK)
        return false;

      // Per-point rows/columns are shared by every edge; a conservative
      // whole-trail bound rejects fully-invisible trails first.
      const TrailGatePrologue pro = trail_gate_prologue<W, H>(cr, xc, trail);
      if (pro.rejected)
        return false;
      const float *rows = pro.rows;
      const float *cols = pro.cols;
      if (cols != nullptr) {
        projections = PointProjections::paired({rows, trail.size()},
                                               {cols, trail.size()});
      }

      for (size_t e = 0; e < edges; ++e) {
        HS_PLOT_STALL_START(edge_gate_start);
        const math::Vector &ea = trail[e].pos;
        const math::Vector &eb = trail[e + 1].pos;
        const bool one_dot = edge_fits_one_dot<W, H>(ea, eb);
        count_trail_edge_class(one_dot);
        if (one_dot) {
          bool v = antialiased_dot_visible_in_clip<W, H>(
              cr, xc, rows[e], cols != nullptr ? cols[e] : 0.0f);
          if (e + 1 == edges)
            v = v ||
                antialiased_dot_visible_in_clip<W, H>(
                    cr, xc, rows[e + 1], cols != nullptr ? cols[e + 1] : 0.0f);
          bits[e] = RasterOptions::EDGE_CLASSIFIED |
                    RasterOptions::EDGE_ONE_DOT |
                    (v ? RasterOptions::EDGE_VISIBLE : uint8_t{0});
          if (!v)
            HS_PLOT_RENDER_COUNT(edge_rejects);
          any = any || v;
          HS_PLOT_STALL_STOP(trail_gate, edge_gate_start);
          continue;
        }
        bool v;
        const RawGeodesicGateResult raw = raw_geodesic_edge_gate<W, H>(
            cr, xc, rows[e], rows[e + 1], cols != nullptr ? cols[e] : 0.0f,
            cols != nullptr ? cols[e + 1] : 0.0f, ea, eb);
        if (raw != RawGeodesicGateResult::EXACT_FALLBACK) {
          v = raw == RawGeodesicGateResult::VISIBLE;
        } else {
          count_trail_exact_gate_fallback();
          const GeodesicEdgeSpan es = make_geodesic_edge_span(ea, eb);
          v = exact_geodesic_edge_visible_hoisted<W, H>(cr, xc, rows, cols, e,
                                                        ea, eb, es);
        }
        bits[e] = RasterOptions::EDGE_CLASSIFIED |
                  (v ? RasterOptions::EDGE_VISIBLE : uint8_t{0});
        if (!v)
          HS_PLOT_RENDER_COUNT(edge_rejects);
        any = any || v;
        HS_PLOT_STALL_STOP(trail_gate, edge_gate_start);
      }
    } else {
      for (size_t e = 0; e < edges; ++e) {
        bits[e] = edge_visible_in_clip<W, H>(pipeline, cr, xc, trail[e].pos,
                                             trail[e + 1].pos, nullptr)
                      ? RasterOptions::EDGE_VISIBLE
                      : uint8_t{0};
        any = any || bits[e] != 0;
      }
    }
    if (!any)
      return false;
    HS_PLOT_RENDER_COUNT(visible_trails);
    vis = {bits, edges};

    return true;
  }

  /**
   * @brief Clips, deferred-shades, and rasterizes one prepared polyline on a
   *        frame-time pipeline.
   * @pre @p trail holds at least two points.
   * @details Clipping allocates from `scratch_arena_a` in the caller's
   * per-polyline scope.
   * @tparam W,H Canvas dimensions.
   * @tparam HoistableCull True when the pipeline has no world cull stage,
   *                       so trail positions are gated directly.
   * @tparam SinglePassRaster Emit adaptive samples without a replay cache.
   * @tparam AllowOmitEnd Allow `omit_end` under `open_geodesic`.
   * @tparam PipelineT Render pipeline type.
   * @tparam FragmentShaderT Fragment shader type.
   * @tparam DeferredShaderT Deferred shader type.
   * @param pipeline Frame-time rendering pipeline.
   * @param canvas Destination canvas.
   * @param cartesian_clip Active clip region in Cartesian coordinates.
   * @param clip_active Whether clipping is enabled.
   * @param trail Prepared fragments to draw.
   * @param orig Source points before preparation.
   * @param has_deferred_shader Whether to run deferred shading.
   * @param fragment_shader Shades raster samples.
   * @param deferred_shader Shades every vertex of a trail with a visible edge
   *        before rasterization.
   * @param omit_end Whether to omit the last vertex splat.
   */
  template <int W, int H, bool HoistableCull, bool SinglePassRaster,
            bool AllowOmitEnd = false, typename PipelineT,
            typename FragmentShaderT, typename DeferredShaderT>
  static HS_HOT_INLINE void
  draw_prepared(PipelineT &pipeline, Canvas &canvas,
                const CartesianQuadrantClip &cartesian_clip, bool clip_active,
                Fragments &trail, const ArenaVector<math::Vector> &orig,
                bool has_deferred_shader, FragmentShaderT &fragment_shader,
                DeferredShaderT &deferred_shader, bool omit_end = false) {
    std::span<const uint8_t> vis;
    PointProjections projections;
    if (clip_active &&
        !prepare_trail_visibility<W, H, HoistableCull>(
            pipeline, canvas, cartesian_clip, trail, vis, projections))
      return;
    if (!clip_active)
      HS_PLOT_RENDER_COUNT(visible_trails);

    if constexpr (!std::is_same_v<std::remove_cvref_t<DeferredShaderT>,
                                  std::nullptr_t>) {
      if (has_deferred_shader) {
        HS_PROFILE(plot_ps_deferred);
        for (size_t k = 0; k < trail.size(); ++k)
          deferred_shader(FragmentRegisters(trail[k]), orig[k]);
      }
    }
    {
      HS_PROFILE(plot_ps_raster);
      rasterize<W, H,
                RasterConfig{.single_pass = SinglePassRaster,
                             .open_geodesic = true,
                             .allow_omit_end = AllowOmitEnd}>(
          pipeline, canvas, trail, fragment_shader,
          {.projection = RasterProjection::geodesic(vis),
           .omit_end = omit_end,
           .point_projections = projections});
    }
  }

  /**
   * @brief Shades and plots a single isolated node on a frame-time pipeline.
   * @tparam PipelineT Frame-time pipeline type.
   * @tparam FragmentShaderT Fragment shader type.
   * @param pipeline Frame-time rendering pipeline.
   * @param canvas Destination canvas.
   * @param frag Fragment to shade and draw.
   * @param fragment_shader Shades the fragment in place.
   */
  template <typename PipelineT, typename FragmentShaderT>
  static HS_HOT_INLINE void plot_point(PipelineT &pipeline, Canvas &canvas,
                                       Fragment &frag,
                                       FragmentShaderT &fragment_shader) {
    fragment_shader(frag.pos, frag);
    pipeline.plot(canvas, frag.pos, frag.color.color, frag.age,
                  frag.color.alpha);
  }

  /**
   * @brief Runs the column-time static-source polyline loop over a rigid pose
   *        table.
   * @tparam W,H Canvas dimensions.
   * @tparam ChunkCapacity ColumnChunk vertex capacity.
   * @tparam Attributes Per-vertex chunk attributes.
   * @tparam PipelineT Column-walk pipeline providing sweep_arc() and
   *         pose_table().
   * @tparam EmitChainsFn Callable receiving `(cull, spin, start_pose, end_pose,
   *         end_to_start, draw)`.
   * @param timed_pipeline Column-time pipeline.
   * @param canvas Destination canvas.
   * @param prepared_poses Optional precomputed pose table when pipeline carries
   *        multiple rigid transforms.
   * @param prepared_sweep Rotation bound of @p prepared_poses, radians.
   * @param emit_chains Loop body submitting chains into `draw`.
   * @param nonrigid_reach Extra displacement bound beyond the rigid sweep,
   *        radians.
   */
  template <int W, int H, size_t ChunkCapacity, typename... Attributes,
            typename PipelineT, typename EmitChainsFn>
  static HS_HOT_INLINE void
  run_column_chains(PipelineT &timed_pipeline, Canvas &canvas,
                    const Spacetime::PoseTable *prepared_poses,
                    float prepared_sweep, EmitChainsFn &&emit_chains,
                    float nonrigid_reach = math::RADIANS_PER_COLUMN<W>) {
    const auto cull = Plot::SweptEdgeCull<W>::template of<H>(canvas);
    const float spin =
        prepared_poses ? prepared_sweep : timed_pipeline.sweep_arc();
    const Spacetime::PoseTable *poses_ptr = prepared_poses;
    if (!poses_ptr) {
      if constexpr (requires { timed_pipeline.pose_table(canvas); })
        poses_ptr = timed_pipeline.pose_table(canvas);
    }
    HS_CHECK(poses_ptr != nullptr || PipelineT::world_transform_is_identity,
             "Polyline::run_column_chains requires a PoseTable");
    const math::RotationMatrix start_pose =
        poses_ptr ? poses_ptr->at(0) : math::RotationMatrix{};
    const math::RotationMatrix end_pose =
        poses_ptr ? poses_ptr->at(poses_ptr->times()) : math::RotationMatrix{};
    const math::RotationMatrix end_to_start =
        poses_ptr ? math::rotation_between(end_pose, start_pose)
                  : math::RotationMatrix{};

    ScratchScope chunk_scope(scratch_arena_a);
    Plot::ColumnChainDraw<W, H, ChunkCapacity, PipelineT, Attributes...> draw(
        scratch_arena_a, timed_pipeline, canvas, nonrigid_reach + spin,
        prepared_poses, prepared_sweep);
    emit_chains(cull, spin, start_pose, end_pose, end_to_start, draw);
  }

  /**
   * @brief Draws a chain piece through `draw_forward_edges` when world
   *        stages are not rigid pose tables.
   * @tparam W,H Canvas dimensions.
   * @tparam PipelineT Timed world pipeline.
   * @tparam EdgeShadeFn Callable `(size_t head, size_t tail, float s, float t) -> Color4`.
   * @param pipeline Column-time rendering pipeline.
   * @param canvas Destination canvas.
   * @param vertices Source points in chain order.
   * @param edge_shade Shades a sample between two indexed vertices.
   * @param omit_end Whether to omit the last vertex splat.
   */
  template <int W, int H, typename PipelineT, typename EdgeShadeFn>
  static void
  draw_forward_polyline_piece(PipelineT &pipeline, Canvas &canvas,
                              std::span<const math::Vector> vertices,
                              EdgeShadeFn &&edge_shade, bool omit_end) {
    if constexpr (!PipelineT::column_taps_ready) {
      ColumnSplatSink<W, H, PipelineT> sink(pipeline);
      draw_forward_polyline_piece<W, H>(sink, canvas, vertices, edge_shade,
                                        omit_end);
    } else {
      if (vertices.empty())
        return;

      const size_t last = vertices.size() - 1;
      if (last != 0u) {
        const StaticPolyline endpoints{vertices.data(), vertices.size()};
        auto forward_shader = [&](const math::Vector &, Fragment &frag,
                                  float t) {
          const size_t edge_idx = static_cast<size_t>(frag.v2);
          frag.color = edge_shade(edge_idx, edge_idx + 1, frag.v0, t);
        };
        draw_forward_edges<W, H>(pipeline, canvas, last, endpoints,
                                 forward_shader, nullptr, false, true);
      }

      if (!omit_end) {
        auto shade_vertex = [&](const math::Vector &, Fragment &frag, float t) {
          frag.color = edge_shade(last, last, 0.0f, t);
        };
        Plot::draw_forward_vertex<W, H>(pipeline, canvas, vertices[last],
                                        shade_vertex);
      }
    }
  }
};

} // namespace Plot
