/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <cmath>
#include <new>
#include "core/memory.h"
#include "core/render/placement.h"
#include "core/render/ring.h"
#include "core/render/plot/column_forward.h"
#include "core/render/plot/shapes.h"
#include "core/render/spacetime/pose_table.h"

/** @file placed.h
 * @brief Plot draws of local geometry placed forward ahead of a pipeline at
 * each destination column's sampling time. */

namespace Plot {

/**
 * @brief A placement prepared at each column time of one sweep and at the
 *        frame end, in arena storage.
 * @tparam W Canvas width.
 * @tparam PlacementT Render::Placement type.
 * @details Entry `i` holds the placement at fraction `i / (W / 2)`, the time
 * first-arm column `i` and its opposite column share; entry `W / 2` holds the
 * frame end. Other fractions prepare the placement on demand.
 */
template <int W, typename PlacementT> class PlacementTimes {
public:
  using AtTime = typename PlacementT::AtTime; ///< Prepared placement.
  static constexpr int TIMES = W / 2;         ///< Distinct column times.

  /**
   * @brief Prepares every column time.
   * @param placement Placement to prepare; must outlive this.
   * @param arena Arena receiving the entries, reclaimed by the caller.
   */
  PlacementTimes(const PlacementT &placement, Arena &arena)
      : placement(&placement), entries(arena.allocate_n<AtTime>(TIMES + 1)) {
    for (int i = 0; i <= TIMES; ++i)
      ::new (static_cast<void *>(entries + i))
          AtTime(placement.at(static_cast<float>(i) / TIMES));
  }

  /**
   * @brief Places a local point at a frame fraction.
   * @param local Unit local point.
   * @param t Frame fraction in [0, 1].
   * @return @p local placed by the entry at @p t, or by the placement
   *         prepared at @p t off the column-time grid.
   */
  HS_HOT_INLINE math::Vector operator()(const math::Vector &local,
                                        float t) const {
    const float s = t * static_cast<float>(TIMES);
    const int i = static_cast<int>(lroundf(s));
    if (i >= 0 && i <= TIMES && static_cast<float>(i) / TIMES == t)
      return entries[i].to_display(local);
    return placement->at(t).to_display(local);
  }

private:
  const PlacementT *placement; ///< Placement prepared off the grid.
  AtTime *entries;             ///< Placement at each time index.
};

/**
 * @brief Draws edges of local geometry placed forward at column time.
 * @tparam W,H Canvas dimensions.
 * @tparam PipelineT Pipeline drawn into after the placement.
 * @tparam PlacementT Render::Placement type.
 * @tparam Endpoints Callable `(size_t edge, float t, math::Vector &a,
 *         math::Vector &b)` writing an edge's local endpoints at frame
 *         fraction t.
 * @tparam Shader Callable `(const math::Vector &position, Fragment &f,
 *         float t)`.
 * @param pipeline Destination pipeline.
 * @param canvas Destination canvas.
 * @param placement Placement taking local points to the pipeline's input.
 * @param count Edge count.
 * @param endpoints Local endpoint evaluator.
 * @param shader Sample shader.
 * @param source_positions Shaders receive local rather than world positions.
 * @param chained Each edge leaves its end vertex to the next edge.
 * @details Each edge is the local great-circle arc between its endpoints;
 * every lattice sample lands where the placement and the pipeline's world
 * stages send it at the time of each column it reaches, the frame end on a
 * flat surface. Without history stages, column plots are shaded grouped by
 * column time (ForwardEdges::group_by_time()).
 */
template <int W, int H, typename PipelineT, typename PlacementT,
          typename Endpoints, typename Shader>
HS_FLASH_MEMBER void draw_placed_edges(PipelineT &pipeline, Canvas &canvas,
                                       const PlacementT &placement,
                                       size_t count, const Endpoints &endpoints,
                                       Shader &&shader, bool source_positions,
                                       bool chained) {
  if constexpr (!PipelineT::column_taps_ready) {
    ColumnSplatSink<W, H, PipelineT> sink(pipeline);
    draw_placed_edges<W, H>(sink, canvas, placement, count, endpoints, shader,
                            source_positions, chained);
  } else {
    ScratchScope scope(scratch_arena_b);
    const PlacementTimes<W, PlacementT> times(placement, scratch_arena_b);
    draw_edges_ahead<W, H, true>(pipeline, canvas, count, endpoints, shader,
                                 times, source_positions, chained);
  }
}

namespace detail {
/**
 * @brief Draws a closed polyline on the W-angle material grid through a
 *        non-rigid placement.
 * @tparam W,H Canvas dimensions.
 * @tparam PipelineT,PlacementT,Endpoints,ShaderT Pipeline, placement,
 *         endpoint and shader types.
 * @param pipeline Destination pipeline.
 * @param canvas Destination canvas.
 * @param placement Placement taking local points to the pipeline's input.
 * @param endpoints Local endpoints of the W / @p stride grid edges.
 * @param shader Fragment shader, optionally reading time; v0 is progress and
 *        v2 the material vertex index.
 * @param stride Material-grid stride, dividing W/2.
 * @param source_positions Shaders receive local rather than world positions.
 */
template <int W, int H, typename PipelineT, typename PlacementT,
          typename Endpoints, typename ShaderT>
HS_FLASH_MEMBER void
draw_placed_grid_edges(PipelineT &pipeline, Canvas &canvas,
                       const PlacementT &placement, const Endpoints &endpoints,
                       ShaderT &shader, int stride, bool source_positions) {
  draw_placed_edges<W, H>(
      pipeline, canvas, placement, W / stride, endpoints,
      [&](const math::Vector &p, Fragment &f, float t) {
        f.v2 = (f.v2 + f.v0) * stride;
        f.v0 = f.v2 / W;
        Spacetime::shade_at_time(shader, t, p, f);
      },
      source_positions, true);
}
} // namespace detail

/**
 * @brief Draws a closed polyline of local geometry placed forward at column
 *        time.
 * @tparam W,H Canvas dimensions.
 * @tparam PipelineT,PlacementT,ShaderT Pipeline, placement and shader types.
 * @param pipeline Destination pipeline.
 * @param canvas Destination canvas.
 * @param placement Placement taking local points to the pipeline's input.
 * @param geometry Local vertex evaluator on the W-angle grid; its
 *        source_positions selects local or world shading positions.
 * @param shader Fragment shader, optionally reading time; v0 is progress and
 *        v2 the material vertex index.
 * @param stride Material-grid stride, dividing W/2.
 * @details A rigid placement becomes column-time poses ahead of the
 * pipeline, drawn by draw_ring_columns(); a non-rigid one maps each lattice
 * sample forward through PlacementTimes.
 */
template <int W, int H, typename PipelineT, typename PlacementT,
          typename ShaderT>
HS_FLASH_MEMBER void draw_placed_ring_columns(PipelineT &pipeline,
                                              Canvas &canvas,
                                              const PlacementT &placement,
                                              const GeometryCallback &geometry,
                                              ShaderT shader, int stride = 1) {
  if constexpr (PlacementT::RIGID) {
    ScratchScope scope(scratch_arena_b);
    auto *poses = scratch_arena_b.make<Spacetime::PoseTable>();
    poses->bind(scratch_arena_b, W);
    poses->build_from([&](int, float t) {
      return math::RotationMatrix(placement.at(t).pose());
    });
    if (geometry.source_positions)
      draw_ring_columns<W, H, true>(pipeline, canvas, geometry, shader, poses,
                                    placement.sweep_arc(), stride);
    else
      draw_ring_columns<W, H>(pipeline, canvas, geometry, shader, poses,
                              placement.sweep_arc(), stride);
  } else {
    const size_t count = W / stride;
    const auto endpoints = [&](size_t edge, float t, math::Vector &a,
                               math::Vector &b) {
      a = geometry.evaluate(edge * stride, t);
      b = geometry.evaluate(((edge + 1) % count) * stride, t);
    };
    detail::draw_placed_grid_edges<W, H>(pipeline, canvas, placement, endpoints,
                                         shader, stride,
                                         geometry.source_positions);
  }
}

/**
 * @brief Draws a local ring placed forward at column time.
 * @tparam W,H Canvas dimensions.
 * @tparam PipelineT,PlacementT,ShaderT Pipeline, placement and shader types.
 * @param pipeline Destination pipeline.
 * @param canvas Destination canvas.
 * @param placement Placement taking local points to the pipeline's input.
 * @param ring Local ring.
 * @param shader Fragment shader `(position, fragment, t)`; v0 is the ring's
 *        progress and v2 the material vertex index.
 * @param source_positions Shaders receive local rather than world positions.
 * @details Under a non-rigid placement the ring's local vertices are
 * evaluated once into scratch storage and each sample's local point once per
 * draw; only the placement and the pipeline's world stages are evaluated at
 * each column time.
 */
template <int W, int H, typename PipelineT, typename PlacementT,
          typename ShaderT>
HS_FLASH_MEMBER void draw_placed_ring(PipelineT &pipeline, Canvas &canvas,
                                      const PlacementT &placement,
                                      const Render::Ring &ring, ShaderT shader,
                                      bool source_positions = true) {
  const math::Basis basis = ring.progress_basis();
  const float cos_polar = cosf(ring.polar());
  const float sin_polar = sinf(ring.polar());
  const int stride = Ring::timed_stride<W>(ring.radius, ring.radius);
  if constexpr (PlacementT::RIGID) {
    const auto vertex = [&](size_t i, float) {
      return ring_vertex<W>(basis, cos_polar, sin_polar, i);
    };
    GeometryCallback geometry{vertex};
    geometry.source_positions = source_positions;
    draw_placed_ring_columns<W, H>(pipeline, canvas, placement, geometry,
                                   shader, stride);
  } else {
    ScratchScope scope(scratch_arena_b);
    const size_t count = W / stride;
    math::Vector *vertices = scratch_arena_b.allocate_n<math::Vector>(count);
    for (size_t i = 0; i < count; ++i)
      vertices[i] = ring_vertex<W>(basis, cos_polar, sin_polar, i * stride);
    detail::draw_placed_grid_edges<W, H>(pipeline, canvas, placement,
                                         StaticPolyline{vertices, count},
                                         shader, stride, source_positions);
  }
}

} // namespace Plot
