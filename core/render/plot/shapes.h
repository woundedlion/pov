/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/render/plot/column_walk.h"
#include "core/render/render_policy.h"
#include "core/render/ring.h"
#include <algorithm>
#include <concepts>
#include <cmath>
#include <iterator>
#include "core/math/geometry.h"
#include "core/render/shading.h"
#include "core/render/canvas.h"
#include "core/engine/concepts.h"
#include "core/memory.h"
#include "core/render/plot/raster.h"
#include "core/render/plot/point_route.h"

/**
 * @file shapes.h
 * @brief Stroke primitives over the shared fragment-draw prelude.
 */

namespace Plot {

/** @brief Polar direction with a shared multiplication order.
 * @param basis Polar frame.
 * @param cos_r,sin_r Cosine and sine of the radial angle.
 * @param cos_t,sin_t Cosine and sine of the azimuth.
 * @return Direction assembled from the frame axes. */
HS_HOT_INLINE inline math::Vector polar_point(const math::Basis &basis,
                                              float cos_r, float sin_r,
                                              float cos_t, float sin_t) {
  return (basis.v * cos_r) + (basis.u * (cos_t * sin_r)) +
         (basis.w * (sin_t * sin_r));
}

/**
 * @brief Inner/outer radius ratio for star shapes.
 */
inline constexpr float STAR_INNER_RATIO = Render::STAR_INNER_RATIO;

/**
 * @brief Per-primitive geometry/rasterization options for draw_fragments.
 *
 * Every field but `capacity` defaults to an open geodesic line;
 * closed-ring primitives set `omit_end`.
 */
struct FragmentDrawParams {
  size_t capacity;         /**< Fragment buffer reservation (per-primitive). */
  bool close_loop = false; /**< Passed to rasterize (closes last→first edge). */
  bool omit_end =
      false; /**< Skip the final endpoint plot of an open line, so abutting arcs tile without a double-plot. */
  const math::Basis *planar_basis =
      nullptr; /**< Planar projection basis (null = geodesic). */
  Fragment *loop_seam =
      nullptr; /**< Optional closing target with seam-specific registers. */
};

/**
 * @brief Run the shared per-primitive draw ritual.
 *
 * Opens a ScratchScope, binds a Fragments buffer, fills it, applies the
 * optional vertex shader, and rasterizes.
 *
 * @tparam W,H Rasterization resolution (pixel grid).
 * @tparam PipelineT Render pipeline type.
 * @tparam FillFn Callable (Fragments &) -> void supplying the primitive's
 *                sampling.
 * @param pipeline Render pipeline.
 * @param canvas Target canvas.
 * @param vertex_shader Optional per-vertex shader.
 * @param fragment_shader Per-fragment shader.
 * @param params Per-primitive capacity / close-loop / planar-basis options.
 * @param fill Fills the bound Fragments buffer with the primitive's samples.
 */
template <int W, int H, typename PipelineT, typename FillFn>
inline void draw_fragments(PipelineT &pipeline, Canvas &canvas,
                           VertexShaderRef vertex_shader,
                           FragmentShaderRef fragment_shader,
                           const FragmentDrawParams &params, FillFn &&fill) {
  HS_CHECK(params.loop_seam == nullptr || params.close_loop,
           "a raster seam fragment requires a closed loop");
  ScratchScope frag_guard(scratch_arena_a);
  Fragments points;
  points.bind(scratch_arena_a, params.capacity);
  fill(points);
  apply_vertex_shader(vertex_shader, points);
  if (params.loop_seam != nullptr && vertex_shader)
    vertex_shader(*params.loop_seam);
  rasterize<W, H>(
      pipeline, canvas, points, fragment_shader,
      {.loop = params.close_loop ? RasterLoop::closed(params.loop_seam)
                                 : RasterLoop{},
       .projection = params.planar_basis
                         ? RasterProjection::planar(*params.planar_basis)
                         : RasterProjection{},
       .omit_end = params.omit_end});
}

/**
 * @brief Draws a geodesic line between two points.
 * Registers:
 *  v0: line progress (0..1)
 *  v1: Arc Length (radians)
 */
struct Line {
  /**
   * @brief One fragment at arc fraction t on a geodesic edge.
   * @param f1 Start fragment.
   * @param f2 End fragment.
   * @param es Shared setup from make_geodesic_edge_span(f1.pos, f2.pos); must
   *        have an axis.
   * @param perp cross(es.axis, f1.pos), the arc's start tangent direction.
   * @param t Arc fraction in [0, 1]; endpoint positions reproduce f1/f2 exactly.
   * @return Fragment with v0=t, v1=arc length, v2=0, and other registers
   *         interpolated from f1/f2.
   */
  static Fragment sample_point(const Fragment &f1, const Fragment &f2,
                               const GeodesicEdgeSpan &es,
                               const math::Vector &perp, float t) {
    Fragment f = Fragment::lerp(f1, f2, t);
    if (t <= 0.0f)
      f.pos = f1.pos;
    else if (t >= 1.0f)
      f.pos = f2.pos;
    else {
      // Approximate trig leaves c^2+s^2 != 1; vector_to_pixel requires a unit
      // position.
      float s, c;
      math::fast_sincosf_0_pi(es.total * t, s, c);
      math::Vector p = (f1.pos * c) + (perp * s);
      HS_PLOT_COUNT(normalizations);
      f.pos = p * math::fast_rsqrt(math::dot(p, p));
    }

    f.v0 = t;
    f.v1 = es.total * t;
    f.v2 = 0.0f;
    return f;
  }

  /**
   * @brief Samples a geodesic line between two points.
   * @param points Output fragment list; density+1 fragments are appended
   * (2 when the edge collapses to a dot).
   * @param f1 Start fragment.
   * @param f2 End fragment.
   * @param density Number of sub-segments (>=1); the line is sampled at
   *                density+1 evenly-parameterized points.
   */
  static void sample(Fragments &points, const Fragment &f1, const Fragment &f2,
                     int density = 1) {
    sample(points, f1, f2, make_geodesic_edge_span(f1.pos, f2.pos), density);
  }

  /**
   * @brief sample() from a precomputed edge span.
   * @param points Output fragment list; density+1 fragments are appended
   * (2 when the edge collapses to a dot).
   * @param f1 Start fragment.
   * @param f2 End fragment.
   * @param es Shared setup from make_geodesic_edge_span(f1.pos, f2.pos).
   * @param density Number of sub-segments (>=1); the line is sampled at
   *                density+1 evenly-parameterized points.
   */
  static void sample(Fragments &points, const Fragment &f1, const Fragment &f2,
                     const GeodesicEdgeSpan &es, int density = 1) {
    HS_CHECK(density >= 1, "Line::sample: density %d < 1", density);

    if (!es.have_axis) {
      Fragment f = f1;
      f.v0 = f.v1 = f.v2 = 0.0f;
      points.push_back(f);
      points.push_back(f); // draw at least a dot
      return;
    }

    const math::Vector perp = math::cross(es.axis, f1.pos);
    for (int i = 0; i <= density; ++i)
      points.push_back(
          sample_point(f1, f2, es, perp, static_cast<float>(i) / density));
  }

  /**
   * @brief Draws a geodesic line.
   * @tparam W,H Rasterization resolution.
   * @tparam PipelineT Render pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param f1 Start fragment.
   * @param f2 End fragment.
   * @param fragment_shader Shader function.
   * @param vertex_shader Optional vertex shader.
   */
  template <int W, int H, typename PipelineT = PipelineRef>
  static void draw(PipelineT &pipeline, Canvas &canvas, const Fragment &f1,
                   const Fragment &f2, FragmentShaderRef fragment_shader,
                   VertexShaderRef vertex_shader) {
    draw_fragments<W, H>(pipeline, canvas, vertex_shader, fragment_shader,
                         {.capacity = 4},
                         [&](Fragments &points) { sample(points, f1, f2); });
  }

  /**
   * @brief Draws a geodesic line without a vertex shader.
   * @tparam W,H Rasterization resolution.
   * @tparam PipelineT Render pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param f1 Start fragment.
   * @param f2 End fragment.
   * @param fragment_shader Shader function.
   */
  template <int W, int H, typename PipelineT = PipelineRef>
  static void draw(PipelineT &pipeline, Canvas &canvas, const Fragment &f1,
                   const Fragment &f2, FragmentShaderRef fragment_shader) {
    draw<W, H>(pipeline, canvas, f1, f2, fragment_shader, {});
  }
};

/**
 * @brief Multiline primitive (Polyline).
 * Registers:
 *  v0: Path Progress (0.0 -> 1.0)
 *  v1: Cumulative Arc Length (radians) — geodesic chord-polygon length
 *  v2: Vertex Index
 * @note v0/v1 accumulate the GEODESIC distance between consecutive control
 *       points (the rendered arc under Multiline's geodesic edges).
 */
struct Multiline {
  /**
   * @brief Samples a multiline path from a container of vertices.
   * @param points Output fragment list; one arc-length-parameterized fragment
   *               is appended per input vertex.
   * @param vertices Iterable container of Fragment.
   * @param closed If true, connects the last point to the first.
   * @return Closing target with continued seam registers when closed; a
   *         default Fragment otherwise.
   */
  static Fragment sample(Fragments &points, const auto &vertices,
                         bool closed = false) {
    auto it = std::begin(vertices);
    auto end = std::end(vertices);

    if (it == end)
      return {};

    float total_len = 0.0f;
    Fragment first = *it;
    Fragment prev = first;
    auto len_it = it;
    ++len_it;

    for (; len_it != end; ++len_it) {
      const Fragment &curr = *len_it;
      total_len += unit_arc_length(prev.pos, curr.pos);
      prev = curr;
    }
    if (closed) {
      total_len += unit_arc_length(prev.pos, first.pos);
    }

    if (total_len < math::EPS_GEOMETRIC) {
      // Avoid divide-by-zero on a degenerate path.
      total_len = 1.0f;
    }

    float current_len = 0.0f;
    it = std::begin(vertices);
    prev = *it;

    Fragment f = prev;
    f.v0 = 0.0f;
    f.v1 = 0.0f;
    f.v2 = 0.0f;
    points.push_back(f);

    ++it;
    int idx = 1;
    for (; it != end; ++it) {
      const Fragment &curr = *it;
      float dist = unit_arc_length(prev.pos, curr.pos);
      current_len += dist;

      f = curr;
      f.v0 = current_len / total_len;
      f.v1 = current_len;
      f.v2 = static_cast<float>(idx++);
      points.push_back(f);
      prev = curr;
    }

    if (closed) {
      float dist = unit_arc_length(prev.pos, first.pos);
      current_len += dist;
      f = first;
      f.v0 = 1.0f;
      f.v1 = current_len;
      f.v2 = static_cast<float>(idx);
      return f;
    }
    return {};
  }

  /**
   * @brief Draws a multiline path.
   * @tparam W,H Rasterization resolution.
   * @tparam PipelineT Render pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param vertices Iterable container of Fragment.
   * @param fragment_shader Shader function.
   * @param vertex_shader Optional vertex shader.
   * @param closed If true, connects the last point to the first.
   */
  template <int W, int H, typename PipelineT = PipelineRef>
  static void draw(PipelineT &pipeline, Canvas &canvas, const auto &vertices,
                   FragmentShaderRef fragment_shader,
                   VertexShaderRef vertex_shader, bool closed = false) {
    Fragment loop_seam;
    draw_fragments<W, H>(pipeline, canvas, vertex_shader, fragment_shader,
                         {.capacity = vertices.size() + 1,
                          .close_loop = closed,
                          .loop_seam = closed ? &loop_seam : nullptr},
                         [&](Fragments &points) {
                           loop_seam = sample(points, vertices, closed);
                         });
  }

  /**
   * @brief Draws a multiline path without a vertex shader.
   * @tparam W,H Rasterization resolution.
   * @tparam PipelineT Render pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param vertices Iterable container of Fragment.
   * @param fragment_shader Shader function.
   * @param closed If true, connects the last point to the first.
   */
  template <int W, int H, typename PipelineT = PipelineRef>
  static void draw(PipelineT &pipeline, Canvas &canvas, const auto &vertices,
                   FragmentShaderRef fragment_shader, bool closed = false) {
    draw<W, H>(pipeline, canvas, vertices, fragment_shader, {}, closed);
  }
};

/**
 * @brief Samples a closed parametric ring of `num_verts` vertices and appends
 * the overlap-close vertex.
 * @tparam PosFn Callable (int i) -> Vector giving vertex i's unit-sphere position.
 * @param points Output fragment list; num_verts+1 fragments are appended.
 * @param num_verts Number of ring vertices (i in [0, num_verts)).
 * @param pos_fn Returns the unit-sphere position of vertex i.
 * @details Registers — v0: perimeter progress (i / num_verts), v1: arc length
 * from vertex 0, v2: vertex index, age: 0. The close vertex repeats vertex 0
 * with v0 = 1 and the arc continued across the wrap edge, so an `omit_end`
 * rasterize has no UV seam. Under a planar basis the rasterizer overrides v0/v1.
 */
template <typename PosFn>
inline void sample_closed_ring(Fragments &points, int num_verts, PosFn pos_fn) {
  HS_CHECK(num_verts >= 1, "sample_closed_ring: num_verts %d < 1", num_verts);
  float cumulative_len = 0.0f;
  size_t start_idx = points.size();
  for (int i = 0; i < num_verts; i++) {
    Fragment f;
    f.pos = pos_fn(i);
    if (i > 0)
      cumulative_len += unit_arc_length(points.back().pos, f.pos);
    f.v0 = static_cast<float>(i) / num_verts;
    f.v1 = cumulative_len;
    f.v2 = static_cast<float>(i);
    f.age = 0;
    points.push_back(f);
  }

  // Manual close (overlap): duplicate vertex 0 with continued arc length.
  Fragment last = points[start_idx];
  cumulative_len += unit_arc_length(points.back().pos, last.pos);
  last.v0 = 1.0f;
  last.v1 = cumulative_len;
  last.v2 = static_cast<float>(num_verts);
  points.push_back(last);
}

/**
 * @brief Tangent-plane vector at LUT index i rotated by phase.
 * @details Angle-addition identity: cos/sin(θ+φ) from the precomputed θ-grid,
 * then (u·cos_t + w·sin_t).
 * @tparam W,H Rasterization resolution; the TrigLUT grid.
 * @param i LUT index in [0, W).
 * @param u First tangent-plane axis.
 * @param w Second tangent-plane axis.
 * @param cos_phase cos of the phase.
 * @param sin_phase sin of the phase.
 * @return The rotated tangent-plane vector.
 */
template <int W, int H>
static inline math::Vector ring_tangent(int i, const math::Vector &u,
                                        const math::Vector &w, float cos_phase,
                                        float sin_phase) {
  HS_AUDIT_CHECK(i >= 0 && i < W);
  float cos_t = math::TrigLUT<W, H>::cos_theta(i) * cos_phase -
                math::TrigLUT<W, H>::sin_theta[i] * sin_phase;
  float sin_t = math::TrigLUT<W, H>::sin_theta[i] * cos_phase +
                math::TrigLUT<W, H>::cos_theta(i) * sin_phase;
  return (u * cos_t) + (w * sin_t);
}

/**
 * @brief LUT index stride that samples a ring at ~one control point per screen
 *        pixel of its circumference.
 * @tparam W Rasterization width; the LUT grid and the equatorial column count.
 * @param r_val sin of the ring's colatitude — its circumference is 2π·r_val.
 * @details stride <= 1/r_val holds consecutive control points within the
 * rasterizer's base_step (2π/W). r_val is floored at 1/MAX_STRIDE, keeping a
 * sub-pixel ring at MIN_RING_SAMPLES vertices and the reciprocal finite.
 * @return LUT index stride, at least 1.
 */
template <int W> static inline int ring_lut_stride(float r_val) {
  constexpr int MIN_RING_SAMPLES = 8;
  constexpr int MAX_STRIDE = std::max(1, W / MIN_RING_SAMPLES);
  const float inv = 1.0f / fmaxf(r_val, 1.0f / static_cast<float>(MAX_STRIDE));
  return std::max(1, static_cast<int>(inv));
}

/** @brief Antipode-folded working basis and the ring's colatitude trig. */
struct RingFrame {
  math::Basis basis; ///< Working basis, flipped to the antipode past radius 1.
  float theta_eq;    ///< Ring colatitude (radians).
  float sin_theta;   ///< Tangent-plane radius of the ring.
  float cos_theta;   ///< Ring offset along the pole axis.
};

/** @brief Evaluates a circular vertex with exact half-turn tangent symmetry.
 * @tparam W Material angle grid size.
 * @param basis Ring basis with u at progress 0.
 * @param cos_polar,sin_polar Cosine and sine of the colatitude.
 * @param index Material vertex index in [0, W).
 * @return Unit ring direction. */
template <int W>
HS_HOT_INLINE math::Vector ring_vertex(const math::Basis &basis,
                                       float cos_polar, float sin_polar,
                                       size_t index) {
  const float angle = float(index % (W / 2)) * (2.0f * math::PI_F / W);
  auto tangent = basis.u * cosf(angle) + basis.w * sinf(angle);
  if (index >= W / 2)
    tangent = -tangent;
  return (basis.v * cos_polar + tangent * sin_polar).normalized();
}

/** @brief Evaluates a circular vertex from its colatitude.
 * @tparam W Material angle grid size.
 * @param basis Ring basis with u at progress 0.
 * @param polar Colatitude in radians.
 * @param index Material vertex index in [0, W).
 * @return Unit ring direction. */
template <int W>
HS_HOT_INLINE math::Vector ring_vertex(const math::Basis &basis, float polar,
                                       size_t index) {
  return ring_vertex<W>(basis, cosf(polar), sinf(polar), index);
}

/// Whether ring columns evaluate each vertex at the sample time.
template <typename PipelineT>
inline constexpr bool FORWARD_RING_COLUMNS =
    PipelineT::has_world_stage &&
    (!POSE_WORLD_STAGES<PipelineT> || PipelineT::any_3d_history);

/** @brief Draws a closed polyline over a frame interval.
 * @tparam W,H Canvas dimensions.
 * @tparam PipelineT,ShaderT Pipeline and fragment shader types.
 * @param pipeline Rendering pipeline.
 * @param canvas Destination canvas.
 * @param geometry Vertex evaluator at the frame endpoints and at each column
 *        time on the forward route. Only evaluate, path and vertex_path are
 *        read.
 * @param shader Fragment shader, optionally reading time.
 * @param poses Optional column-time world poses, applied ahead of the
 *        pipeline's world stages.
 * @param spin Bound on the rotation of @p poses over the frame, radians.
 * @param stride Material-grid stride, dividing W/2.
 * @tparam SOURCE_POSITIONS Shaders receive positions before @p poses rather
 *         than world positions.
 * @details Vertex indices run from zero through W-1. The endpoint route
 * captures vertices in arena storage and follows constant-rate great-circle
 * arcs between captures. Each spatial copy of the world stages is walked
 * separately. World stages that are not rotations, or that record history,
 * evaluate vertices exactly and map each sample forward at its column times. */
template <int W, int H, bool SOURCE_POSITIONS = false, typename PipelineT,
          typename ShaderT>
HS_HOT_FLASH_MEMBER void
draw_ring_columns(PipelineT &pipeline, Canvas &canvas,
                  const GeometryCallback &geometry, ShaderT shader,
                  const Spacetime::PoseTable *poses = nullptr,
                  float spin = 0.0f, int stride = 1) {
  if constexpr (FORWARD_RING_COLUMNS<PipelineT>) {
    if constexpr (!PipelineT::column_taps_ready) {
      ColumnSplatSink<W, H, PipelineT> sink(pipeline);
      draw_ring_columns<W, H, SOURCE_POSITIONS>(sink, canvas, geometry, shader,
                                                poses, spin, stride);
    } else {
      const size_t count = W / stride;
      auto endpoints = [&](size_t edge, float t, math::Vector &a,
                           math::Vector &b) {
        a = geometry.evaluate(edge * stride, t);
        b = geometry.evaluate(((edge + 1) % count) * stride, t);
      };
      draw_forward_edges<W, H>(
          pipeline, canvas, count, endpoints,
          [&](const math::Vector &p, Fragment &f, float t) {
            f.v2 = (f.v2 + f.v0) * stride;
            f.v0 = f.v2 / W;
            Spacetime::shade_at_time(shader, t, p, f);
          },
          poses, SOURCE_POSITIONS, true);
    }
  } else if constexpr (PipelineT::has_world_stage ||
                       !PipelineT::column_taps_ready) {
    auto &screen = screen_stages(pipeline);
    using ScreenT = std::remove_reference_t<decltype(screen)>;
    const int copies = pipeline.copy_count();
    for (int copy = 0; copy < copies; ++copy) {
      pipeline.select_copy(copy);
      ScratchScope poses_scope(scratch_arena_b);
      const Spacetime::PoseTable *copy_poses =
          column_world_poses<W>(pipeline, canvas, poses, scratch_arena_b);
      const float copy_spin = spin + pipeline.sweep_arc();
      if constexpr (ScreenT::column_taps_ready) {
        draw_ring_columns<W, H, SOURCE_POSITIONS>(
            screen, canvas, geometry, shader, copy_poses, copy_spin, stride);
      } else {
        ColumnSplatSink<W, H, ScreenT> sink(screen);
        draw_ring_columns<W, H, SOURCE_POSITIONS>(
            sink, canvas, geometry, shader, copy_poses, copy_spin, stride);
      }
    }
    pipeline.select_copy(0);
  } else {
    ScratchScope storage(scratch_arena_b);
    const size_t count = W / stride;
    Spacetime::Worldlines<> motion;
    motion.bind(scratch_arena_b, count);
    auto *vertices = scratch_arena_b.allocate_n<math::Vector>(count);
    auto *edges = scratch_arena_b.allocate_n<MeshEdge>(count);
    float motion_bound = sqrtf(geometry.path.second);
    motion.begin_frame(count, false);
    for (size_t i = 0; i < count; ++i) {
      Spacetime::count_geometry<
          &Spacetime::GeometryCounters::endpoint_evaluations>();
      motion.capture_end(i, geometry.evaluate(i * stride, 0.0f));
    }
    motion.begin_frame(count, true);
    for (size_t i = 0; i < count; ++i) {
      Spacetime::count_geometry<
          &Spacetime::GeometryCounters::endpoint_evaluations>();
      vertices[i] = geometry.evaluate(i * stride, 1.0f);
      motion.capture_end(i, vertices[i]);
      const auto bound = geometry.vertex_path ? geometry.vertex_path(i * stride)
                                              : geometry.path;
      motion_bound = fmaxf(motion_bound, sqrtf(bound.second));
      motion.choose(i, bound, 0.0f, true);
      edges[i] = {static_cast<uint16_t>(i),
                  static_cast<uint16_t>((i + 1) % count)};
    }
    PointRoute<W, H> route;
    route.prepare(canvas, motion_bound + spin);
    const auto world_position = [&](const math::Vector &local,
                                    float t) HS_HOT_INLINE {
      return (poses ? poses->rotate(local, t) : local).normalized();
    };
    const auto world = [&](size_t vertex, float t) HS_HOT_INLINE {
      return world_position(motion.worldline(vertex).at(t), t);
    };
    const math::Vector first_start = world(0, 0.0f);
    const math::Vector first_end = world(0, 1.0f);
    math::Vector starts[2] = {first_start, {}};
    math::Vector ends[2] = {first_end, {}};
    size_t edge_count = 0;
    for (size_t i = 0; i < count; ++i) {
      const size_t next = (i + 1) % count;
      starts[1] = next == 0 ? first_start : world(next, 0.0f);
      ends[1] = next == 0 ? first_end : world(next, 1.0f);
      GeodesicEdgeSampler arcs[2];
      if (EdgeWorldsheet::steady_lattice<W, H>(starts, ends, 1, arcs) == 1 &&
          EdgeWorldsheet::pieces_of<W, H>(arcs[0]) <= 0.5f &&
          EdgeWorldsheet::pieces_of<W, H>(arcs[1]) <= 0.5f) {
        const auto path = motion.worldline(i);
        const auto local_middle = path.at(0.5f);
        const auto middle = world_position(local_middle, 0.5f);
        route.plot(
            pipeline, canvas, ends[0],
            [&]() HS_HOT_INLINE { return starts[0]; },
            [&](float t) HS_HOT_INLINE {
              Fragment f;
              const auto local = path.at(t);
              if constexpr (SOURCE_POSITIONS)
                f.pos = local.normalized();
              else
                f.pos = world_position(local, t);
              f.v0 = float(i * stride) / W;
              f.v2 = float(i * stride);
              Spacetime::shade_at_time(shader, t, f.pos, f);
              return f.color;
            },
            middle - (starts[0] + ends[0]) * 0.5f);
      } else {
        edges[edge_count++] = edges[i];
      }
      starts[0] = starts[1];
      ends[0] = ends[1];
    }
    ScratchScope registers(scratch_arena_a);
    Fragments points;
    points.bind(scratch_arena_a, 2);
    PipelineRef erased = timed_pipeline_ref(pipeline, canvas);
    erased.select_copy(0);
    auto timed_shader = [&](const math::Vector &p, Fragment &f,
                            float t) HS_HOT_INLINE {
      const auto &edge = edges[static_cast<size_t>(f.v2)];
      f.v2 = (float(edge.u) + f.v0) * stride;
      f.v0 = f.v2 / W;
      Spacetime::shade_at_time(shader, t, p, f);
    };
    const EdgeBatch batch{.count = edge_count,
                          .prepare = &prepare_timed_edge,
                          .vertices = vertices,
                          .motion = motion,
                          .pairs = edges,
                          .chained = true,
                          .rigid_lattice = true};
    rasterize_column_edges<W, H, {.timed = true, .column_edge_lengths = true}>(
        erased, canvas, points, TimedShaderRef(timed_shader), batch, poses,
        motion_bound + spin, SOURCE_POSITIONS, spin,
        ColumnWalkFrame<W, H>::of(canvas));
  }
}

/**
 * @brief Resolves the frame of a radius-(0-2) ring drawn on `basis`.
 * @param basis Orientation basis.
 * @param radius Angular radius (0-2).
 * @details Folds radius > 1 to the antipode, then derives the colatitude and
 * its sine/cosine.
 * @return The ring's frame.
 */
inline RingFrame ring_frame(const math::Basis &basis, float radius) {
  auto res = math::get_antipode(basis, radius);
  const float theta_eq = res.second * (math::PI_F / 2.0f);
  return {res.first, theta_eq, sinf(theta_eq), cosf(theta_eq)};
}

/**
 * @brief Ring primitives over a Render::Ring.
 * Registers:
 *  v0: Progress (0.0 -> 1.0) under the Render::Ring rule
 *  v1: Cumulative arc length (radians), still route only
 *  v2: Index
 */
struct Ring {
  /** @brief Material-grid stride resolving the largest frame circumference.
   * @tparam W Canvas width.
   * @param start_radius,end_radius Frame endpoint radii, in hemisphere units.
   * @return A stride dividing the half-turn grid. */
  template <int W>
  static int timed_stride(float start_radius, float end_radius) {
    const float lo = fminf(start_radius, end_radius);
    const float hi = fmaxf(start_radius, end_radius);
    const float sine = lo <= 1.0f && hi >= 1.0f
                           ? 1.0f
                           : fmaxf(sinf(lo * (math::PI_F * 0.5f)),
                                   sinf(hi * (math::PI_F * 0.5f)));
    int stride = ring_lut_stride<W>(sine);
    while ((W / 2) % stride != 0)
      --stride;
    return stride;
  }

  /** @brief Draws a ring from endpoint vertex motion at column time.
   * @details The column-time route sets only v0 and v2.
   * @tparam W,H Canvas dimensions.
   * @tparam PipelineT,ShaderT Pipeline and shader types.
   * @param pipeline Rendering pipeline.
   * @param canvas Destination canvas.
   * @param ring Frame-end ring; a flat surface draws it still.
   * @param shader Fragment shader, optionally reading time.
   * @param geometry Vertex paths on the W-angle grid, vertex i at progress
   *        i / W of @p ring's rule. Only evaluate, path and vertex_path are
   *        read; shaders receive world positions.
   * @param start_radius Frame-start radius. */
  template <int W, int H, typename PipelineT, typename ShaderT>
  HS_HOT_FLASH_MEMBER static void
  draw_timed(PipelineT &pipeline, Canvas &canvas, const Render::Ring &ring,
             ShaderT shader, const GeometryCallback &geometry,
             float start_radius) {
    if (Spacetime::flat_surface()) {
      auto still = [&](const math::Vector &p, Fragment &f) HS_HOT_INLINE {
        Spacetime::shade_at_time(shader, 1.0f, p, f);
      };
      draw<W, H>(pipeline, canvas, ring, still);
      return;
    }
    draw_ring_columns<W, H>(pipeline, canvas, geometry, shader, nullptr, 0.0f,
                            timed_stride<W>(start_radius, ring.radius));
  }

  /** @brief Draws a growing ring across its retained and current ages.
   * @tparam W,H Canvas dimensions.
   * @tparam PipelineT,GrowthT,FadeT,ShaderT,BoundT Drawing callables.
   * @param pipeline Rendering pipeline.
   * @param canvas Destination canvas.
   * @param ring Frame-end ring; its basis and phase origin hold at every age.
   * @param age Current age.
   * @param previous_age Retained age.
   * @param life Slot lifetime; on the final frame (`age + 1 == life`), holds
   *        the current age instead of sweeping from the retained age.
   * @param has_history Whether a retained age exists.
   * @param opacity Current fade.
   * @param growth Radius at an age, in hemisphere units.
   * @param fade Fade at an intermediate age.
   * @param shader Shades a fragment with its resolved fade.
   * @param bound Motion bound from age span and frame-start radius. */
  template <int W, int H, typename PipelineT, typename GrowthT, typename FadeT,
            typename ShaderT, typename BoundT>
  HS_HOT_INLINE static void
  draw_growing(PipelineT &pipeline, Canvas &canvas, const Render::Ring &ring,
               int age, int previous_age, int life, bool has_history,
               float opacity, GrowthT growth, FadeT fade, ShaderT shader,
               BoundT bound) {
    const math::Basis basis = ring.progress_basis();
    const float start_age =
        has_history && age + 1 < life ? float(previous_age) : float(age);
    const auto age_at = [&](float time) {
      return start_age + (float(age) - start_age) * time;
    };
    const auto fragment = [&](const math::Vector &point, Fragment &f,
                              float time) {
      shader(point, f, time == 1.0f ? opacity : fade(age_at(time)));
    };
    const float polar[2] = {growth(age_at(0.0f)) * (math::PI_F * 0.5f),
                            growth(age_at(1.0f)) * (math::PI_F * 0.5f)};
    const float cos_polar[2] = {cosf(polar[0]), cosf(polar[1])};
    const float sin_polar[2] = {sinf(polar[0]), sinf(polar[1])};
    const auto vertex = [&](size_t i, float time) {
      if constexpr (FORWARD_RING_COLUMNS<PipelineT>) {
        if (time != 0.0f && time != 1.0f)
          return ring_vertex<W>(basis,
                                growth(age_at(time)) * (math::PI_F * 0.5f), i);
      }
      const size_t endpoint = time == 1.0f;
      return ring_vertex<W>(basis, cos_polar[endpoint], sin_polar[endpoint], i);
    };
    const float start_radius = growth(start_age);
    GeometryCallback geometry{vertex,
                              bound(float(age) - start_age, start_radius)};
    draw_timed<W, H>(pipeline, canvas, ring, fragment, geometry, start_radius);
  }

  /**
   * @brief Samples a closed ring at `num_samples` evenly-spaced angles.
   * @param points Output fragment list; num_samples+1 fragments are appended.
   * @param ring Ring to sample; sample i sits at progress i / num_samples.
   * @param num_samples Number of evenly-spaced samples around the ring.
   * @details Runtime sample count; appends an overlap-close vertex. v1 is the
   * analytic arc length (theta·sin(theta_eq), theta_eq being the ring's
   * colatitude).
   */
  static void sample(Fragments &points, const Render::Ring &ring,
                     int num_samples) {
    HS_CHECK(num_samples >= 1, "Ring::sample: num_samples %d < 1", num_samples);
    const math::Vector &v = ring.basis.v;
    const math::Vector &u = ring.basis.u;
    const math::Vector &w = ring.basis.w;
    const float theta_eq = ring.polar();
    const float r_val = fmaxf(0.0f, sinf(theta_eq));
    const float d_val = cosf(theta_eq);
    const float phase = ring.phase_origin;

    const float step = 2.0f * math::PI_F / num_samples;

    math::Vector
        first_pos; // Reused for the overlap-close vertex (i == 0 position).
    for (int i = 0; i < num_samples; i++) {
      float theta = i * step;
      float t = theta + phase;
      math::Vector u_temp = (u * cosf(t)) + (w * sinf(t));

      Fragment f;
      HS_PLOT_COUNT(normalizations);
      f.pos = ((v * d_val) + (u_temp * r_val)).normalized();
      if (i == 0)
        first_pos = f.pos;
      f.v0 = static_cast<float>(i) / num_samples;
      f.v1 = theta * r_val;
      f.v2 = static_cast<float>(i);
      f.age = 0;

      points.push_back(f);
    }

    // Manual Close (Overlap): the close vertex at theta == 2π has the same
    // position as the i == 0 vertex; reusing it also avoids the float error a
    // literal 2π+φ argument introduces.
    Fragment f;
    f.pos = first_pos;
    f.v0 = 1.0f;
    f.v1 = 2.0f * math::PI_F * r_val;
    f.v2 = static_cast<float>(num_samples);
    f.age = 0;
    points.push_back(f);
  }

  /**
   * @brief Closed ring on the LUT angle grid — LUT-optimized.
   * @tparam W,H Rasterization resolution; W is the LUT grid.
   * @param points Output fragment list; ceil(W/stride)+1 fragments are appended,
   *               at most W+1.
   * @param ring Ring to sample; grid index i sits at progress i / W.
   * @details Samples the TrigLUT<W,H> θ grid (i*2π/W) with one angle addition
   * against the phase origin. ring_lut_stride skips grid indices a ring
   * narrower than the equator cannot resolve; v0/v1/v2 stay keyed to the grid
   * index.
   */
  template <int W, int H>
  static void sample(Fragments &points, const Render::Ring &ring) {
    const math::Vector &v = ring.basis.v;
    const math::Vector &u = ring.basis.u;
    const math::Vector &w = ring.basis.w;
    const float theta_eq = ring.polar();
    const float r_val = fmaxf(0.0f, sinf(theta_eq));
    const float d_val = cosf(theta_eq);
    const float phase = ring.phase_origin;

    const float STEP = 2.0f * math::PI_F / W;
    const int stride = ring_lut_stride<W>(r_val);

    if (!math::TrigLUT<W, H>::initialized)
      math::TrigLUT<W, H>::init();
    const float cos_phase = cosf(phase);
    const float sin_phase = sinf(phase);

    for (int i = 0; i < W; i += stride) {
      math::Vector u_temp = ring_tangent<W, H>(i, u, w, cos_phase, sin_phase);

      Fragment f;
      HS_PLOT_COUNT(normalizations);
      f.pos = ((v * d_val) + (u_temp * r_val)).normalized();
      f.v0 = static_cast<float>(i) / W;
      f.v1 = (i * STEP) * r_val;
      f.v2 = static_cast<float>(i);
      f.age = 0;

      points.push_back(f);
    }

    // Manual Close (Overlap): θ = 2π folds to (cos φ, sin φ) by periodicity.
    Fragment f;
    math::Vector u_temp = (u * cos_phase) + (w * sin_phase);
    HS_PLOT_COUNT(normalizations);
    f.pos = ((v * d_val) + (u_temp * r_val)).normalized();
    f.v0 = 1.0f;
    f.v1 = (2.0f * math::PI_F) * r_val;
    f.v2 = static_cast<float>(W);
    f.age = 0;
    points.push_back(f);
  }

  /**
   * @brief Draws a ring.
   * @tparam W,H Rasterization resolution.
   * @tparam PipelineT Render pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param ring Ring to draw.
   * @param fragment_shader Shader function.
   * @param vertex_shader Optional vertex shader.
   */
  template <int W, int H, typename PipelineT = PipelineRef>
  static void draw(PipelineT &pipeline, Canvas &canvas,
                   const Render::Ring &ring, FragmentShaderRef fragment_shader,
                   VertexShaderRef vertex_shader) {
    draw_fragments<W, H>(
        pipeline, canvas, vertex_shader, fragment_shader,
        {.capacity = W + 2, .omit_end = true},
        [&](Fragments &points) { sample<W, H>(points, ring); });
  }

  /**
   * @brief Draws a ring without a vertex shader.
   * @tparam W,H Rasterization resolution.
   * @tparam PipelineT Render pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param ring Ring to draw.
   * @param fragment_shader Shader function.
   */
  template <int W, int H, typename PipelineT = PipelineRef>
  static void draw(PipelineT &pipeline, Canvas &canvas,
                   const Render::Ring &ring,
                   FragmentShaderRef fragment_shader) {
    draw<W, H>(pipeline, canvas, ring, fragment_shader, {});
  }
};

/**
 * @brief Azimuthal-equidistant edge projection policy.
 * @note Selects PLANAR (azimuthal-equidistant) edges, with a geodesic fallback
 *       near the chart antipode. The rasterizer derives v0/v1 from the selected
 *       rendered path.
 */
struct PlanarProjection {
  /**
   * @brief Chart basis for a shape of @p radius drawn on @p basis.
   * @param basis Shape orientation basis.
   * @param radius Shape radius (0-2); past 1 the chart centers on the
   * antipode.
   * @param storage Receives the chart basis.
   * @return Pointer to @p storage.
   */
  static const math::Basis *edge_basis(const math::Basis &basis, float radius,
                                       math::Basis &storage) {
    storage = radius > 1.0f ? planar_chart_basis(-basis.v) : basis;
    return &storage;
  }

  /** @brief No-op; the rasterizer derives planar v1. */
  static void finish_polygon_sample(Fragments &, size_t) {}
};

/** @brief Great-circle edge projection. */
struct GeodesicProjection {
  /** @brief No chart; edges are great circles.
   *  @return nullptr. */
  static const math::Basis *edge_basis(const math::Basis &, float,
                                       math::Basis &) {
    return nullptr;
  }

  /**
   * @brief Writes cumulative great-circle arc length into v1.
   * @param points Fragment list holding the sampled polygon.
   * @param start_idx Index of the polygon's first fragment.
   */
  static void finish_polygon_sample(Fragments &points, size_t start_idx) {
    float cumulative_length = 0.0f;
    for (size_t i = start_idx; i < points.size(); ++i) {
      if (i > start_idx)
        cumulative_length += unit_arc_length(points[i - 1].pos, points[i].pos);
      points[i].v1 = cumulative_length;
    }
  }
};

/** @brief Polygon with projection-selected edges. */
template <typename Projection> struct Polygon {
  /**
   * @brief Samples a polygon.
   * @param points Output fragment list; num_sides+1 fragments are appended.
   * @param basis Orientation basis.
   * @param radius Polygon radius.
   * @param num_sides Number of sides.
   * @param phase Rotation phase (radians).
   * @details Past radius 1 the corners sit on the antipodal basis
   * (math::get_antipode) at radius 2 − r.
   */
  static void sample(Fragments &points, const math::Basis &basis, float radius,
                     int num_sides, float phase = 0) {
    HS_CHECK(num_sides >= 1, "Polygon::sample: num_sides %d < 1", num_sides);
    const size_t start_idx = points.size();
    const auto corners = math::get_antipode(basis, radius);
    Ring::sample(points,
                 Render::Ring(corners.first, corners.second,
                              phase + math::PI_F / num_sides),
                 num_sides);
    Projection::finish_polygon_sample(points, start_idx);
  }

  /**
   * @brief Draws a polygon.
   * @tparam W,H Rasterization resolution.
   * @tparam PipelineT Render pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param basis Orientation basis.
   * @param radius Polygon radius.
   * @param num_sides Number of sides.
   * @param fragment_shader Shader function.
   * @param vertex_shader Optional vertex shader.
   * @param phase Rotation phase.
   */
  template <int W, int H, typename PipelineT = PipelineRef>
  static void draw(PipelineT &pipeline, Canvas &canvas,
                   const math::Basis &basis, float radius, int num_sides,
                   FragmentShaderRef fragment_shader,
                   VertexShaderRef vertex_shader, float phase = 0) {
    HS_CHECK(num_sides >= 1, "Polygon::draw: num_sides %d < 1", num_sides);
    math::Basis projection_basis;
    const math::Basis *edge_basis =
        Projection::edge_basis(basis, radius, projection_basis);

    draw_fragments<W, H>(pipeline, canvas, vertex_shader, fragment_shader,
                         {.capacity = static_cast<size_t>(num_sides + 2),
                          .omit_end = true,
                          .planar_basis = edge_basis},
                         [&](Fragments &points) {
                           sample(points, basis, radius, num_sides, phase);
                         });
  }

  /**
   * @brief Draws a polygon without a vertex shader.
   * @tparam W,H Rasterization resolution.
   * @tparam PipelineT Render pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param basis Orientation basis.
   * @param radius Polygon radius.
   * @param num_sides Number of sides.
   * @param fragment_shader Shader function.
   * @param phase Rotation phase.
   */
  template <int W, int H, typename PipelineT = PipelineRef>
  static void draw(PipelineT &pipeline, Canvas &canvas,
                   const math::Basis &basis, float radius, int num_sides,
                   FragmentShaderRef fragment_shader, float phase = 0) {
    draw<W, H>(pipeline, canvas, basis, radius, num_sides, fragment_shader, {},
               phase);
  }
};

/**
 * @brief Distorted Ring.
 * Registers:
 *  v0: Angular progress (0.0 -> 1.0)
 *  v1: Cumulative arc length (radians), still route only
 *  v2: Index
 */
struct DistortedRing {
  /** @brief Draws a warped ring from constant-rate great-circle vertex paths
   * and world poses.
   * @details The column-time route sets only v0 and v2.
   * @tparam W,H Canvas dimensions.
   * @tparam PipelineT,ShaderT Pipeline and shader types.
   * @param pipeline Rendering pipeline.
   * @param canvas Destination canvas.
   * @param basis Frame-end world basis for the still draw.
   * @param radius Ring radius.
   * @param shift_fn Frame-end radial distortion for the still draw.
   * @param shader Fragment shader, optionally reading time.
   * @param geometry Source vertex endpoint evaluator. Only evaluate, path
   *        and vertex_path are read; shaders receive world positions.
   * @param poses Column-time world poses.
   * @param spin Bound on the poses' rotation over the frame, radians. */
  template <int W, int H, typename PipelineT, typename ShaderT>
  HS_HOT_FLASH_MEMBER static void
  draw_timed(PipelineT &pipeline, Canvas &canvas, const math::Basis &basis,
             float radius, ScalarFn shift_fn, ShaderT shader,
             const GeometryCallback &geometry,
             const Spacetime::PoseTable *poses, float spin) {
    if (Spacetime::flat_surface()) {
      auto still = [&](const math::Vector &p, Fragment &f) HS_HOT_INLINE {
        Spacetime::shade_at_time(shader, 1.0f, p, f);
      };
      draw<W, H>(pipeline, canvas, basis, radius, shift_fn, still);
      return;
    }
    draw_ring_columns<W, H>(pipeline, canvas, geometry, shader, poses, spin);
  }

  /**
   * @brief Calculates a single point on a distorted ring.
   * @param shift_fn Radial distortion sampled at angle/(2π).
   * @param basis Orientation basis.
   * @param radius Base radius.
   * @param angle Angular position around the ring (radians).
   * @return Normalized unit sphere point on the distorted ring.
   * @details Same geometry as sample() at phase 0, computed with direct
   * cosf/sinf, so not bit-identical to sample(). A ring drawn with a non-zero
   * phase is rotated away from the returned point.
   */
  static math::Vector fn_point(ScalarFn shift_fn, const math::Basis &basis,
                               float radius, float angle) {
    const RingFrame frame = ring_frame(basis, radius);
    const math::Vector &v = frame.basis.v;
    const math::Vector &u = frame.basis.u;
    const math::Vector &w = frame.basis.w;

    const float polar = frame.theta_eq + shift_fn(angle / (2.0f * math::PI_F));
    math::Vector u_temp = (u * cosf(angle)) + (w * sinf(angle));
    HS_PLOT_COUNT(normalizations);
    return ((v * cosf(polar)) + (u_temp * sinf(polar))).normalized();
  }

  /**
   * @brief Samples a distorted ring.
   * @tparam W,H Rasterization resolution (drives the W-sample count and LUT).
   * @param points Output fragment list; W+1 fragments are appended.
   * @param basis Orientation basis.
   * @param radius Base radius.
   * @param shift_fn Radial distortion sampled per vertex.
   * @param phase Rotation phase (radians).
   */
  template <int W, int H>
  static void sample(Fragments &points, const math::Basis &basis, float radius,
                     ScalarFn shift_fn, float phase = 0) {
    const RingFrame frame = ring_frame(basis, radius);
    const math::Vector &v = frame.basis.v;
    const math::Vector &u = frame.basis.u;
    const math::Vector &w = frame.basis.w;
    const float r_val = frame.sin_theta;
    const float d_val = frame.cos_theta;

    const int NUM_SAMPLES = W;
    const float STEP = 2.0f * math::PI_F / NUM_SAMPLES;

    // Precompute phase for angle-addition: cos/sin(θ+φ) via TrigLUT
    if (!math::TrigLUT<W, H>::initialized)
      math::TrigLUT<W, H>::init();
    const float cos_phase = cosf(phase);
    const float sin_phase = sinf(phase);

    sample_closed_ring(points, NUM_SAMPLES, [&](int i) {
      float theta = i * STEP;
      math::Vector u_temp = ring_tangent<W, H>(i, u, w, cos_phase, sin_phase);

      float shift = shift_fn(theta / (2.0f * math::PI_F));
      float cos_shift = cosf(shift);
      float sin_shift = sinf(shift);

      float v_scale = d_val * cos_shift - r_val * sin_shift;
      float u_scale = r_val * cos_shift + d_val * sin_shift;

      HS_PLOT_COUNT(normalizations);
      return ((v * v_scale) + (u_temp * u_scale)).normalized();
    });
  }

  /**
   * @brief Draws a distorted ring.
   * @tparam W,H Rasterization resolution.
   * @tparam PipelineT Render pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param basis Orientation basis.
   * @param radius Base radius.
   * @param shift_fn Distortion function.
   * @param fragment_shader Shader function.
   * @param vertex_shader Optional vertex shader.
   * @param phase Rotation phase.
   */
  template <int W, int H, typename PipelineT = PipelineRef>
  static void draw(PipelineT &pipeline, Canvas &canvas,
                   const math::Basis &basis, float radius, ScalarFn shift_fn,
                   FragmentShaderRef fragment_shader,
                   VertexShaderRef vertex_shader, float phase = 0) {
    draw_fragments<W, H>(pipeline, canvas, vertex_shader, fragment_shader,
                         {.capacity = W + 2, .omit_end = true},
                         [&](Fragments &points) {
                           sample<W, H>(points, basis, radius, shift_fn, phase);
                         });
  }

  /**
   * @brief Draws a distorted ring without a vertex shader.
   * @tparam W,H Rasterization resolution.
   * @tparam PipelineT Render pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param basis Orientation basis.
   * @param radius Base radius.
   * @param shift_fn Distortion function.
   * @param fragment_shader Shader function.
   * @param phase Rotation phase.
   */
  template <int W, int H, typename PipelineT = PipelineRef>
  static void draw(PipelineT &pipeline, Canvas &canvas,
                   const math::Basis &basis, float radius, ScalarFn shift_fn,
                   FragmentShaderRef fragment_shader, float phase = 0) {
    draw<W, H>(pipeline, canvas, basis, radius, shift_fn, fragment_shader, {},
               phase);
  }
};

/**
 * @brief Star shape with projection-selected edges.
 * Registers:
 *  v0: Perimeter progress (0.0 -> 1.0)
 *  v1: Arc Length (radians)
 *  v2: Vertex index
 */
template <typename Projection> struct Star {
public:
  /** @brief Sine/cosine values shared by every vertex at one radius. */
  struct RadiusTrig {
    float sine[2];   ///< sin of the outer [0] and inner [1] angular radius.
    float cosine[2]; ///< cos of the outer [0] and inner [1] angular radius.
  };

  /** @brief Sine/cosine values shared by every angular step. */
  struct StepTrig {
    float sine;   ///< sin of the half-side step PI / num_sides.
    float cosine; ///< cos of the half-side step PI / num_sides.
  };

private:
  static void sample_positions_impl(Fragments &points,
                                    const math::Basis &work_basis,
                                    int num_sides, float phase,
                                    const RadiusTrig &radius_trig,
                                    const StepTrig &step_trig) {
    const size_t start_idx = points.size();
    float cos_theta = cosf(phase);
    float sin_theta = sinf(phase);
    for (int i = 0; i < num_sides * 2; ++i) {
      Fragment f;
      const float sin_r = radius_trig.sine[i & 1];
      const float cos_r = radius_trig.cosine[i & 1];
      f.pos = polar_point(work_basis, cos_r, sin_r, cos_theta, sin_theta);
      points.push_back(f);
      const float next_cos =
          cos_theta * step_trig.cosine - sin_theta * step_trig.sine;
      sin_theta = sin_theta * step_trig.cosine + cos_theta * step_trig.sine;
      cos_theta = next_cos;
    }
    points.push_back(points[start_idx]);
  }

  template <bool EmitRegisters>
  static void sample_impl(Fragments &points, const math::Basis &basis,
                          float radius, int num_sides, float phase) {
    HS_CHECK(num_sides >= 1, "Star::sample: num_sides %d < 1", num_sides);
    const RingFrame frame = ring_frame(basis, radius);

    float inner_radius = frame.theta_eq * STAR_INNER_RATIO;
    float angle_step = math::PI_F / num_sides;
    const float sin_radius[2] = {frame.sin_theta, sinf(inner_radius)};
    const float cos_radius[2] = {frame.cos_theta, cosf(inner_radius)};

    if constexpr (EmitRegisters) {
      auto position = [&](int i) {
        float theta = phase + i * angle_step;
        float sin_r = sin_radius[i & 1];
        float cos_r = cos_radius[i & 1];
        float cos_t = cosf(theta);
        float sin_t = sinf(theta);
        math::Vector p = polar_point(frame.basis, cos_r, sin_r, cos_t, sin_t);
        HS_PLOT_COUNT(normalizations);
        p.normalize();
        return p;
      };
      sample_closed_ring(points, num_sides * 2, position);
    } else {
      const RadiusTrig radius_trig = {
          {sin_radius[0], sin_radius[1]},
          {cos_radius[0], cos_radius[1]},
      };
      const StepTrig step_trig = {sinf(angle_step), cosf(angle_step)};
      sample_positions_impl(points, frame.basis, num_sides, phase, radius_trig,
                            step_trig);
    }
  }

  template <bool EmitRegisters>
  static void sample_continuous_impl(Fragments &points,
                                     const math::Basis &basis, float radius,
                                     int num_sides, float phase) {
    HS_CHECK(num_sides >= 1, "Star::sample_continuous: num_sides %d < 1",
             num_sides);
    HS_CHECK(radius >= 0.0f && radius <= 2.0f,
             "Star::sample_continuous: radius %d/1000 outside [0, 2]",
             (radius > -1.0e6f && radius < 1.0e6f)
                 ? static_cast<int>(radius * 1000.0f)
                 : static_cast<int>(INT32_MIN));

    const float outer_radius = radius * (math::PI_F / 2.0f);
    const float inner_radius =
        radius <= 1.0f
            ? outer_radius * STAR_INNER_RATIO
            : STAR_INNER_RATIO * (math::PI_F / 2.0f) +
                  (radius - 1.0f) *
                      (math::PI_F - STAR_INNER_RATIO * (math::PI_F / 2.0f));
    const float angle_step = math::PI_F / num_sides;
    const float sin_radius[2] = {sinf(outer_radius), sinf(inner_radius)};
    const float cos_radius[2] = {cosf(outer_radius), cosf(inner_radius)};

    auto position = [&](int i) {
      const float theta = phase + i * angle_step;
      const float sin_r = sin_radius[i & 1];
      const float cos_r = cos_radius[i & 1];
      math::Vector p =
          polar_point(basis, cos_r, sin_r, cosf(theta), sinf(theta));
      HS_PLOT_COUNT(normalizations);
      p.normalize();
      return p;
    };

    if constexpr (EmitRegisters) {
      sample_closed_ring(points, num_sides * 2, position);
    } else {
      const size_t start_idx = points.size();
      for (int i = 0; i < num_sides * 2; ++i) {
        Fragment f;
        f.pos = position(i);
        points.push_back(f);
      }
      points.push_back(points[start_idx]);
    }
  }

public:
  /** @brief Computes reusable radius trigonometry for position-only sampling.
   *  @param radius Outer radius (0-2).
   *  @return Outer and inner radius trig. */
  static RadiusTrig radius_trig(float radius) {
    const float work_radius = radius > 1.0f ? 2.0f - radius : radius;
    const float outer_radius = work_radius * (math::PI_F / 2.0f);
    const float inner_radius = outer_radius * STAR_INNER_RATIO;
    return {{sinf(outer_radius), sinf(inner_radius)},
            {cosf(outer_radius), cosf(inner_radius)}};
  }

  /** @brief Computes reusable angular-step trigonometry for a side count.
   *  @param num_sides Number of points.
   *  @return Step trig. */
  static StepTrig step_trig(int num_sides) {
    const float angle_step = math::PI_F / num_sides;
    return {sinf(angle_step), cosf(angle_step)};
  }

  /**
   * @brief Samples a star shape.
   * @param points Output fragment list; num_sides*2+1 fragments are appended.
   * @param basis Orientation basis.
   * @param radius Outer radius.
   * @param num_sides Number of points.
   * @param phase Rotation phase (radians).
   */
  static void sample(Fragments &points, const math::Basis &basis, float radius,
                     int num_sides, float phase = 0) {
    sample_impl<true>(points, basis, radius, num_sides, phase);
  }

  /**
   * @brief Samples only star positions, leaving fragment registers at defaults.
   * @param points Output fragment list; num_sides*2+1 fragments are appended.
   * @param basis Orientation basis.
   * @param radius Outer radius.
   * @param num_sides Number of points.
   * @param phase Rotation phase (radians).
   * @note Steps the vertex angle by an angle-addition recurrence and skips the
   *   per-vertex normalize sample() does; positions come back off-unit by
   *   ~4e-6, inside what rasterize()'s fast paths plot verbatim.
   */
  static void sample_positions(Fragments &points, const math::Basis &basis,
                               float radius, int num_sides, float phase = 0) {
    sample_impl<false>(points, basis, radius, num_sides, phase);
  }

  /**
   * @brief Samples positions with caller-cached trigonometric values.
   * @param points Output fragment list; num_sides*2+1 fragments are appended.
   * @param basis Orientation basis.
   * @param radius Outer radius.
   * @param num_sides Number of points.
   * @param phase Rotation phase (radians).
   * @param radius_trig radius_trig() of @p radius.
   * @param step_trig step_trig() of @p num_sides.
   */
  static void sample_positions(Fragments &points, const math::Basis &basis,
                               float radius, int num_sides, float phase,
                               const RadiusTrig &radius_trig,
                               const StepTrig &step_trig) {
    HS_CHECK(num_sides >= 1, "Star::sample_positions: num_sides %d < 1",
             num_sides);
#if HS_ENABLE_STRUCTURAL_AUDITS
    const RadiusTrig expected_radius = Star::radius_trig(radius);
    const StepTrig expected_step = Star::step_trig(num_sides);
    bool cache_matches = true;
    for (int i = 0; i < 2; ++i) {
      cache_matches &=
          fabsf(radius_trig.sine[i] - expected_radius.sine[i]) < 1e-6f;
      cache_matches &=
          fabsf(radius_trig.cosine[i] - expected_radius.cosine[i]) < 1e-6f;
    }
    cache_matches &= fabsf(step_trig.sine - expected_step.sine) < 1e-6f;
    cache_matches &= fabsf(step_trig.cosine - expected_step.cosine) < 1e-6f;
    HS_CHECK(cache_matches, "Star: cached trigonometry does not match inputs");
#endif
    const math::Basis work_basis = math::get_antipode(basis, radius).first;
    sample_positions_impl(points, work_basis, num_sides, phase, radius_trig,
                          step_trig);
  }

  /**
   * @brief Samples positions with caller-cached trigonometric values, plus
   *        each vertex's coordinates in the chart its planar edges are straight
   *        in.
   * @param points Output fragment list; num_sides*2+1 fragments are appended.
   * @param chart_x Receives num_sides * 2 chart x coordinates.
   * @param chart_y Receives num_sides * 2 chart y coordinates.
   * @param basis Orientation basis.
   * @param radius Outer radius.
   * @param num_sides Number of points.
   * @param phase Rotation phase (radians).
   * @param radius_trig Star::radius_trig(radius).
   * @param step_trig Star::step_trig(num_sides).
   * @param edge_chart The chart PlanarProjection::edge_basis gives @p radius.
   * @details The coordinates follow the vertex angle recurrence, so no vertex
   * needs an azimuthal projection.
   */
  HS_HOT_FLASH_MEMBER static void
  sample_chart_positions(Fragments &points, float *chart_x, float *chart_y,
                         const math::Basis &basis, float radius, int num_sides,
                         float phase, const RadiusTrig &radius_trig,
                         const StepTrig &step_trig,
                         const math::Basis &edge_chart)
    requires std::same_as<Projection, PlanarProjection>
  {
#if HS_ENABLE_STRUCTURAL_AUDITS
    math::Basis chart_storage;
    const math::Basis &expected_chart =
        *Projection::edge_basis(basis, radius, chart_storage);
    const bool chart_matches =
        (edge_chart.u - expected_chart.u).magnitude() < 1e-6f &&
        (edge_chart.v - expected_chart.v).magnitude() < 1e-6f &&
        (edge_chart.w - expected_chart.w).magnitude() < 1e-6f;
    HS_CHECK(chart_matches, "Star: edge chart does not match inputs");
#endif
    sample_positions(points, basis, radius, num_sides, phase, radius_trig,
                     step_trig);
    float m00 = 1.0f, m01 = 0.0f, m10 = 0.0f, m11 = 1.0f;
    if (radius > 1.0f) {
      const math::Basis work_basis = math::get_antipode(basis, radius).first;
      m00 = math::dot(work_basis.u, edge_chart.u);
      m01 = math::dot(work_basis.w, edge_chart.u);
      m10 = math::dot(work_basis.u, edge_chart.w);
      m11 = math::dot(work_basis.w, edge_chart.w);
    }
    const float work_radius = radius > 1.0f ? 2.0f - radius : radius;
    const float outer = work_radius * (math::PI_F / 2.0f);
    const float chart_radius[2] = {outer, outer * STAR_INNER_RATIO};
    float cos_theta = cosf(phase);
    float sin_theta = sinf(phase);
    for (int i = 0; i < num_sides * 2; ++i) {
      const float r = chart_radius[i & 1];
      chart_x[i] = r * (m00 * cos_theta + m01 * sin_theta);
      chart_y[i] = r * (m10 * cos_theta + m11 * sin_theta);
      const float next_cos =
          cos_theta * step_trig.cosine - sin_theta * step_trig.sine;
      sin_theta = sin_theta * step_trig.cosine + cos_theta * step_trig.sine;
      cos_theta = next_cos;
    }
  }

  /**
   * @brief Samples Star levels that continue to the opposite pole.
   * @param points Output fragment list; num_sides*2+1 fragments are appended.
   * @param basis Orientation basis.
   * @param radius Outer radius in [0, 2].
   * @param num_sides Number of points.
   * @param phase Rotation phase (radians).
   */
  static void sample_continuous(Fragments &points, const math::Basis &basis,
                                float radius, int num_sides, float phase = 0) {
    sample_continuous_impl<true>(points, basis, radius, num_sides, phase);
  }

  /**
   * @brief Samples only positions of Star levels that continue to the opposite
   * pole. Fragment registers keep their defaults.
   * @param points Output fragment list; num_sides*2+1 fragments are appended.
   * @param basis Orientation basis.
   * @param radius Outer radius in [0, 2].
   * @param num_sides Number of points.
   * @param phase Rotation phase (radians).
   */
  static void sample_continuous_positions(Fragments &points,
                                          const math::Basis &basis,
                                          float radius, int num_sides,
                                          float phase = 0) {
    sample_continuous_impl<false>(points, basis, radius, num_sides, phase);
  }

  /**
   * @brief Draws a star.
   * @tparam W,H Rasterization resolution.
   * @tparam PipelineT Render pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param basis Orientation basis.
   * @param radius Outer radius.
   * @param num_sides Number of points.
   * @param fragment_shader Shader function.
   * @param vertex_shader Optional vertex shader.
   * @param phase Rotation phase.
   */
  template <int W, int H, typename PipelineT = PipelineRef>
  static void draw(PipelineT &pipeline, Canvas &canvas,
                   const math::Basis &basis, float radius, int num_sides,
                   FragmentShaderRef fragment_shader,
                   VertexShaderRef vertex_shader, float phase = 0) {
    HS_CHECK(num_sides >= 1, "Star::draw: num_sides %d < 1", num_sides);
    math::Basis projection_basis;
    const math::Basis *edge_basis =
        Projection::edge_basis(basis, radius, projection_basis);

    draw_fragments<W, H>(pipeline, canvas, vertex_shader, fragment_shader,
                         {.capacity = static_cast<size_t>(num_sides * 2 + 2),
                          .omit_end = true,
                          .planar_basis = edge_basis},
                         [&](Fragments &points) {
                           sample(points, basis, radius, num_sides, phase);
                         });
  }

  /**
   * @brief Draws a Star level across the equator.
   * @note GeodesicProjection stays continuous across radius 1;
   * PlanarProjection switches charts there and may jump.
   * @tparam W,H Rasterization resolution.
   * @tparam PipelineT Render pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param basis Orientation basis.
   * @param radius Outer radius in [0, 2].
   * @param num_sides Number of points.
   * @param fragment_shader Shader function.
   * @param phase Rotation phase (radians).
   */
  template <int W, int H, typename PipelineT = PipelineRef>
  static void draw_continuous(PipelineT &pipeline, Canvas &canvas,
                              const math::Basis &basis, float radius,
                              int num_sides, FragmentShaderRef fragment_shader,
                              float phase = 0) {
    HS_CHECK(num_sides >= 1, "Star::draw_continuous: num_sides %d < 1",
             num_sides);
    math::Basis projection_basis;
    const math::Basis *edge_basis =
        Projection::edge_basis(basis, radius, projection_basis);

    draw_fragments<W, H>(pipeline, canvas, {}, fragment_shader,
                         {.capacity = static_cast<size_t>(num_sides * 2 + 2),
                          .omit_end = true,
                          .planar_basis = edge_basis},
                         [&](Fragments &points) {
                           sample_continuous(points, basis, radius, num_sides,
                                             phase);
                         });
  }

  /**
   * @brief Draws a star without a vertex shader.
   * @tparam W,H Rasterization resolution.
   * @tparam PipelineT Render pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param basis Orientation basis.
   * @param radius Outer radius.
   * @param num_sides Number of points.
   * @param fragment_shader Shader function.
   * @param phase Rotation phase.
   */
  template <int W, int H, typename PipelineT = PipelineRef>
  static void draw(PipelineT &pipeline, Canvas &canvas,
                   const math::Basis &basis, float radius, int num_sides,
                   FragmentShaderRef fragment_shader, float phase = 0) {
    draw<W, H>(pipeline, canvas, basis, radius, num_sides, fragment_shader, {},
               phase);
  }
};

/**
 * @brief Flower shape.
 * Registers:
 *  v0: Perimeter progress (0.0 -> 1.0)
 *  v1: Arc Length (radians) — cumulative rendered arc
 *  v2: Vertex index
 * @note Selects PLANAR (azimuthal-equidistant) edges, with a geodesic fallback
 *       near the chart antipode. The rasterizer derives v0/v1 from the selected
 *       rendered path.
 */
struct Flower {
  /** @brief Centers the planar petal chart opposite the ring.
   * @param basis Orientation basis.
   * @param radius Outer radius.
   * @return Chart basis in which straight edges bow outward into petals. */
  static math::Basis chart_basis(const math::Basis &basis, float radius) {
    return planar_chart_basis(math::get_antipode(basis, radius).first.v);
  }

  /**
   * @brief Samples a flower shape.
   * @param points Output fragment list; num_sides*2+1 fragments are appended.
   * @param basis Orientation basis.
   * @param radius Outer radius.
   * @param num_sides Number of petals.
   * @param phase Rotation phase (radians).
   */
  static void sample(Fragments &points, const math::Basis &basis, float radius,
                     int num_sides, float phase = 0) {
    HS_CHECK(num_sides >= 1, "Flower::sample: num_sides %d < 1", num_sides);
    const RingFrame frame = ring_frame(basis, radius);

    float apothem = math::PI_F - frame.theta_eq;
    float safe_apothem = fminf(apothem, math::PI_F - 1e-4f);
    float angle_step = math::PI_F / num_sides;
    const float sin_r = sinf(safe_apothem);
    const float cos_r = cosf(safe_apothem);

    sample_closed_ring(points, num_sides * 2, [&](int i) {
      float theta = phase + i * angle_step;
      float cos_t = cosf(theta);
      float sin_t = sinf(theta);
      math::Vector p = polar_point(frame.basis, cos_r, sin_r, cos_t, sin_t);
      HS_PLOT_COUNT(normalizations);
      p.normalize();
      return p;
    });
  }

  /**
   * @brief Draws a flower.
   * @tparam W,H Rasterization resolution.
   * @tparam PipelineT Render pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param basis Orientation basis.
   * @param radius Outer radius.
   * @param num_sides Number of petals.
   * @param fragment_shader Shader function.
   * @param vertex_shader Optional vertex shader.
   * @param phase Rotation phase.
   */
  template <int W, int H, typename PipelineT = PipelineRef>
  static void draw(PipelineT &pipeline, Canvas &canvas,
                   const math::Basis &basis, float radius, int num_sides,
                   FragmentShaderRef fragment_shader,
                   VertexShaderRef vertex_shader, float phase = 0) {
    HS_CHECK(num_sides >= 1, "Flower::draw: num_sides %d < 1", num_sides);
    math::Basis planar_basis = chart_basis(basis, radius);

    draw_fragments<W, H>(pipeline, canvas, vertex_shader, fragment_shader,
                         {.capacity = static_cast<size_t>(num_sides * 2 + 2),
                          .omit_end = true,
                          .planar_basis = &planar_basis},
                         [&](Fragments &points) {
                           sample(points, basis, radius, num_sides, phase);
                         });
  }

  /**
   * @brief Draws a flower without a vertex shader.
   * @tparam W,H Rasterization resolution.
   * @tparam PipelineT Render pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param basis Orientation basis.
   * @param radius Outer radius.
   * @param num_sides Number of petals.
   * @param fragment_shader Shader function.
   * @param phase Rotation phase.
   */
  template <int W, int H, typename PipelineT = PipelineRef>
  static void draw(PipelineT &pipeline, Canvas &canvas,
                   const math::Basis &basis, float radius, int num_sides,
                   FragmentShaderRef fragment_shader, float phase = 0) {
    draw<W, H>(pipeline, canvas, basis, radius, num_sides, fragment_shader, {},
               phase);
  }
};
} // namespace Plot
