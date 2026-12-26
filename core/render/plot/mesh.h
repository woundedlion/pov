/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
#include "core/render/plot/column_walk.h"
#include <algorithm>
#include <cstdint>
#include <span>
#include <tuple>
#include <type_traits>
#include "core/math/geometry.h"
#include "core/render/shading.h"
#include "core/render/clip.h"
#include "core/render/canvas.h"
#include "core/render/pipeline_ref.h"
#include "core/engine/concepts.h"
#include "core/memory.h"
#include "core/containers/triangular_bitset.h"
#include "core/render/plot/point_route.h"
#include "core/render/plot/raster.h"
#include "core/render/plot/shapes.h"
#include "core/mesh/mesh.h"

/**
 * @file mesh.h
 * @brief Plot::Mesh: the edge-deduplicated mesh wireframe stroke.
 */

namespace Plot {

#if HS_ENABLE_TEST_ORACLES
/** @brief Rebuilds the mesh cull span for reference-path comparisons. */
inline bool g_rebuild_mesh_cull_span = false;
#endif

/**
 * @brief Mesh drawing.
 * Registers:
 *  v0: Edge Progress t (0.0 -> 1.0) per edge
 *  v1: Cumulative Arc Length (radians) per edge
 *  v2: Edge index
 */
struct Mesh {
  /** @brief Vertex positions consumed by mesh drawing. */
  struct VertexSpan {
    std::span<const math::Vector> vertices; ///< Source vertex positions.
  };

  /**
   * @brief Max distinct vertices the edge-dedup bitset can track.
   * @details A mesh exceeding this traps while its faces are walked: at render
   * time for the mesh draw() overload, or at setup for extract_edges().
   * Drawing extracted edges does not walk faces.
   */
  static constexpr int DEDUP_CAPACITY = 128;

  /**
   * @brief Fragments one wireframe edge can produce: its two endpoints plus a
   *        cut at every clip-band boundary it crosses.
   */
  static constexpr int EDGE_MAX_POINTS = GEODESIC_CLIP_MAX_SPLITS + 2;

  /**
   * @brief Sample, shade, and rasterize one wireframe edge.
   * @tparam W,H Rasterization resolution.
   * @tparam MeshT Mesh type.
   * @tparam PipelineT Pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param mesh Mesh supplying vertex positions.
   * @param u,v Endpoint vertex indices; must be in bounds.
   * @param edge_index Value written to each fragment's v2 register.
   * @param cb Clip-band cut boundaries, resolved once by the calling draw().
   * @param fragment_shader Shader function.
   * @param vertex_shader Optional vertex shader; displaces the edge's two
   *        endpoints, which then bound one geodesic — it does not deform the
   *        edge's interior.
   * @details The edge is rasterized whole as a great-circle arc; under a clip
   * it is cut at the band's boundaries (geodesic_clip_splits).
   */
  template <int W, int H, typename MeshT, typename PipelineT = PipelineRef>
  static void draw_edge(PipelineT &pipeline, Canvas &canvas, const MeshT &mesh,
                        int u, int v, int edge_index, const ClipCutBounds &cb,
                        FragmentShaderRef fragment_shader,
                        VertexShaderRef vertex_shader) {
    Fragment fu;
    fu.pos = mesh.vertices[u];
    Fragment fv;
    fv.pos = mesh.vertices[v];

    const ClipRegion &cr = canvas.clip();
    const bool clip_active = !cr.is_full();
    const ClipRegion::XClip &xc = canvas.render_x_clip();
    const GeodesicEdgeSpan es = make_geodesic_edge_span(fu.pos, fv.pos);

    // A vertex shader moves the endpoints after this test, so it opts out.
    if constexpr (pipeline_hoistable_cull<PipelineT>()) {
      if (clip_active && !vertex_shader) {
        bool visible;
#if HS_ENABLE_TEST_ORACLES
        if (g_rebuild_mesh_cull_span)
          visible = edge_visible_in_clip<W, H>(pipeline, cr, xc, fu.pos, fv.pos,
                                               nullptr);
        else
#endif
          visible =
              edge_visible_in_clip<W, H>(pipeline, cr, xc, fu.pos, fv.pos, es);
        if (!visible)
          return;
      }
    }

    ScratchScope edge_guard(scratch_arena_a);
    Fragments points;
    points.bind(scratch_arena_a, EDGE_MAX_POINTS);

    bool split = false;
    if constexpr (pipeline_hoistable_cull<PipelineT>())
      split = clip_active && !vertex_shader && es.have_axis;

    float ts[GEODESIC_CLIP_MAX_SPLITS];
    int cuts = 0;
    if (split) {
      cuts = geodesic_clip_splits(fu.pos, fv.pos, es, cb, ts);
      const math::Vector perp = math::cross(es.axis, fu.pos);
      points.push_back(Line::sample_point(fu, fv, es, perp, 0.0f));
      for (int i = 0; i < cuts; ++i)
        points.push_back(Line::sample_point(fu, fv, es, perp, ts[i]));
      points.push_back(Line::sample_point(fu, fv, es, perp, 1.0f));
    } else {
      Line::sample(points, fu, fv, es);
    }

    for (auto &p : points)
      p.v2 = static_cast<float>(edge_index);
    if (vertex_shader) {
      vertex_shader(points[0]);
      vertex_shader(points.back());
    }

    if constexpr (pipeline_hoistable_cull<PipelineT>()) {
      if (clip_active) {
        uint8_t bits[EDGE_MAX_POINTS - 1];
        // no death case: two endpoints plus at most GEODESIC_CLIP_MAX_SPLITS cuts
        HS_CHECK(points.size() >= 2 && points.size() <= EDGE_MAX_POINTS,
                 "Mesh::draw_edge: %d cut points outside [2, %d]",
                 static_cast<int>(points.size()), EDGE_MAX_POINTS);
        if (points.size() == 2 && !vertex_shader) {
          // Uncut, unshaded: already passed the whole-edge test.
          bits[0] = RasterOptions::EDGE_VISIBLE;
        } else if (!gate_trail_edges<W, H>(pipeline, cr, xc, points, bits)) {
          return;
        }
        if (cuts > 0) {
          // Rasterize the cut edge as one segment under the window spanning its
          // visible pieces: the step schedule then matches the unclipped render,
          // so a band's samples land where the full-frame render puts them.
          float window_start = 1.0f;
          float window_end = 0.0f;
          for (int i = 0; i <= cuts; ++i) {
            if ((bits[i] & RasterOptions::EDGE_VISIBLE) == 0)
              continue;
            const float lo = i == 0 ? 0.0f : ts[i - 1];
            const float hi = i == cuts ? 1.0f : ts[i];
            window_start = fminf(window_start, lo);
            window_end = fmaxf(window_end, hi);
          }
          if (window_start > window_end)
            return;
          const Fragment head = points[0];
          const Fragment tail = points.back();
          points.clear();
          points.push_back(head);
          points.push_back(tail);
          bits[0] = RasterOptions::EDGE_VISIBLE;
          rasterize<W, H>(pipeline, canvas, points, fragment_shader,
                          {.projection = RasterProjection::geodesic({bits, 1}),
                           .plot_t_start = window_start,
                           .plot_t_end = window_end});
          return;
        }
        rasterize<W, H>(pipeline, canvas, points, fragment_shader,
                        {.projection = RasterProjection::geodesic(
                             {bits, points.size() - 1})});
        return;
      }
    }
    rasterize<W, H>(pipeline, canvas, points, fragment_shader);
  }

  /**
   * @brief Walk a mesh's faces and invoke fn(u, v) once per unique edge.
   * @tparam MeshT Mesh type.
   * @tparam Fn Per-edge callback type.
   * @param mesh Mesh whose faces are walked for edges.
   * @param visited Caller-owned dedup bitset; cleared before walking.
   * @param fn Invoked as fn(u, v) for the first occurrence of each edge.
   */
  template <typename MeshT, typename Fn>
  static void for_each_unique_edge(const MeshT &mesh,
                                   TriangularBitset<DEDUP_CAPACITY> &visited,
                                   Fn &&fn) {
    visited.clear();

    const uint8_t *fc = mesh.get_face_counts_data();
    size_t num_f = mesh.get_face_counts_size();
    const uint16_t *fi = mesh.get_faces_data();
    size_t fi_size = mesh.get_faces_size();
    size_t offset = 0;

    for (size_t i = 0; i < num_f; ++i) {
      int count = fc[i];

      HS_CHECK(offset + static_cast<size_t>(count) <= fi_size,
               "mesh face span exceeds face index array");

      for (int k = 0; k < count; ++k) {
        int u = fi[offset + k];
        int v = fi[offset + (k + 1) % count];
        int small = std::min(u, v);
        int large = std::max(u, v);

        HS_CHECK(large < DEDUP_CAPACITY,
                 "Mesh edge dedup: vertex index %d >= capacity %d", large,
                 DEDUP_CAPACITY);

        if (!visited.test_and_set(small, large))
          fn(u, v);
      }
      offset += count;
    }
  }

  /**
   * @brief Draws a mesh (wireframe).
   * @tparam W,H Rasterization resolution.
   * @tparam MeshT Mesh type.
   * @tparam PipelineT Render pipeline type.
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param mesh The mesh to draw.
   * @param fragment_shader Shader function.
   * @param vertex_shader Optional vertex shader.
   */
  template <int W, int H, typename MeshT, typename PipelineT = PipelineRef>
  static void draw(PipelineT &pipeline, Canvas &canvas, const MeshT &mesh,
                   FragmentShaderRef fragment_shader,
                   VertexShaderRef vertex_shader) {
    int edge_index = 0;

    // Edge dedup bitset in scratch_arena_b; per-edge scopes use scratch_arena_a.
    ScratchScope visited_guard(scratch_arena_b);
    auto &visited = *scratch_arena_b.make<TriangularBitset<DEDUP_CAPACITY>>();

    const ClipRegion &cr = canvas.clip();
    const ClipCutBounds cb = make_clip_cut_bounds<W, H>(cr, cr.x_clip());

    for_each_unique_edge(mesh, visited, [&](int u, int v) {
      // u and v are nonnegative.
      HS_CHECK(static_cast<size_t>(std::max(u, v)) < mesh.vertices.size(),
               "Mesh::draw: edge vertex index %d >= vertex count %d",
               std::max(u, v), static_cast<int>(mesh.vertices.size()));

      draw_edge<W, H>(pipeline, canvas, mesh, u, v, edge_index, cb,
                      fragment_shader, vertex_shader);

      edge_index++;
    });
  }

  /**
   * @brief Draws a mesh (wireframe) without a vertex shader.
   * @tparam W,H Rasterization resolution.
   * @tparam MeshT Mesh type.
   * @tparam PipelineT Pipeline type (defaults to PipelineRef).
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param mesh The mesh to draw.
   * @param fragment_shader Shader function.
   */
  template <int W, int H, typename MeshT, typename PipelineT = PipelineRef>
  static void draw(PipelineT &pipeline, Canvas &canvas, const MeshT &mesh,
                   FragmentShaderRef fragment_shader) {
    draw<W, H>(pipeline, canvas, mesh, fragment_shader, {});
  }

  /** @brief Precomputed edge pair for static-topology meshes. */
  using Edge = MeshEdge;

  /**
   * @brief Extract unique edges from a mesh (call once at setup time).
   * @tparam MeshT Mesh type.
   * @param mesh Mesh whose faces are walked for unique edges.
   * @param edges Output edge list; deduplicated edges are appended.
   */
  template <typename MeshT>
  static void extract_edges(const MeshT &mesh, ArenaVector<Edge> &edges) {
    // Dedup bitset in scratch_arena_b; `edges` must not be backed by it.
    ScratchScope visited_guard(scratch_arena_b);
    auto &visited = *scratch_arena_b.make<TriangularBitset<DEDUP_CAPACITY>>();

    for_each_unique_edge(mesh, visited, [&](int u, int v) {
      edges.push_back({static_cast<uint16_t>(u), static_cast<uint16_t>(v)});
    });
  }

  /**
   * @brief Extracts one of the two face families of a four-regular mesh.
   * @details The faces two-colour so every edge borders one face of each
   *          colour; walking one colour covers every edge once. Traps on an
   *          open mesh or a non-bipartite dual.
   * @param mesh Closed four-regular mesh.
   * @param edges Output edge list; the selected family's edges are appended.
   * @param scratch Arena for the half-edge mesh and the BFS bookkeeping.
   */
  HS_FLASH_MEMBER static void
  extract_four_regular_edges(const MeshState &mesh, ArenaVector<Edge> &edges,
                             Arena &scratch) {
    ScratchScope guard(scratch);
    HalfEdgeMesh half_edges(scratch, mesh);
    const size_t face_count = mesh.get_face_counts_size();
    uint8_t *colors = scratch.allocate_n<uint8_t>(face_count);
    uint16_t *queue = scratch.allocate_n<uint16_t>(face_count);
    std::fill_n(colors, face_count, static_cast<uint8_t>(UINT8_MAX));

    for (size_t seed = 0; seed < face_count; ++seed) {
      if (colors[seed] != UINT8_MAX)
        continue;
      size_t head = 0;
      size_t tail = 0;
      colors[seed] = 0;
      queue[tail++] = static_cast<uint16_t>(seed);

      while (head < tail) {
        const uint16_t face = queue[head++];
        const uint16_t start = half_edges.faces[face].half_edge;
        uint16_t current = start;
        do {
          const HalfEdge &he = half_edges.half_edges[current];
          HS_CHECK(he.pair != HE_NONE,
                   "extract_four_regular_edges: mesh is not closed");
          const uint16_t adjacent = half_edges.half_edges[he.pair].face;
          const uint8_t adjacent_color = colors[face] ^ 1;
          if (colors[adjacent] == UINT8_MAX) {
            colors[adjacent] = adjacent_color;
            queue[tail++] = adjacent;
          } else {
            HS_CHECK(colors[adjacent] == adjacent_color,
                     "four-regular mesh dual is not bipartite");
          }
          current = he.next;
        } while (current != start);
      }
    }

    const uint8_t *counts = mesh.get_face_counts_data();
    const uint16_t *faces = mesh.get_faces_data();
    size_t offset = 0;
    for (size_t face = 0; face < face_count; ++face) {
      const int count = counts[face];
      if (colors[face] == 0) {
        for (int i = 0; i < count; ++i)
          edges.push_back({faces[offset + i], faces[offset + (i + 1) % count]});
      }
      offset += count;
    }
  }

  /**
   * @brief Index of the edge joining two vertices.
   * @param edges Edge list to search.
   * @param u,v Endpoint vertex indices, in either order.
   * @return The index into @p edges; traps when the edge is absent.
   */
  HS_FLASH_MEMBER static uint16_t
  find_edge_index(const ArenaVector<Edge> &edges, uint16_t u, uint16_t v) {
    for (size_t i = 0; i < edges.size(); ++i) {
      const auto &edge = edges[i];
      if ((edge.u == u && edge.v == v) || (edge.u == v && edge.v == u))
        return static_cast<uint16_t>(i);
    }
    HS_CHECK(false, "find_edge_index: face edge missing from the edge list");
    return 0;
  }

  /**
   * @brief Builds the medial graph of a mesh over its edge midpoints.
   * @details Each face contributes one medial edge per corner, joining the two
   *          original edges that meet there. The output pairs are indices into
   *          @p original_edges, not vertex indices.
   * @param mesh Mesh whose faces are walked.
   * @param original_edges Edge list @p mesh's face edges are looked up in.
   * @param medial_edges Output list; medial edges are appended.
   */
  HS_FLASH_MEMBER static void
  extract_medial_edges(const MeshState &mesh,
                       const ArenaVector<Edge> &original_edges,
                       ArenaVector<Edge> &medial_edges) {
    const uint8_t *counts = mesh.get_face_counts_data();
    const uint16_t *faces = mesh.get_faces_data();
    size_t offset = 0;
    for (size_t face = 0; face < mesh.get_face_counts_size(); ++face) {
      const int count = counts[face];
      if (!count)
        continue;
      const auto edge_at = [&](int i) {
        return find_edge_index(original_edges, faces[offset + i],
                               faces[offset + (i + 1) % count]);
      };
      const uint16_t first = edge_at(0);
      uint16_t previous = first;
      for (int i = 1; i < count; ++i) {
        const uint16_t next = edge_at(i);
        medial_edges.push_back({previous, next});
        previous = next;
      }
      medial_edges.push_back({previous, first});
      offset += count;
    }
  }

  /** @brief Assigns each start sample to the first outgoing edge.
   * @param edges Directed weave edges.
   * @param owners Output edge index per vertex, or UINT16_MAX if absent.
   * @param vertex_count Number of entries in @p owners. */
  HS_FLASH_MEMBER static void
  assign_woven_start_owners(const ArenaVector<Edge> &edges, uint16_t *owners,
                            size_t vertex_count) {
    std::fill_n(owners, vertex_count, UINT16_MAX);
    for (size_t edge_index = 0; edge_index < edges.size(); ++edge_index) {
      const uint16_t vertex = edges[edge_index].u;
      HS_CHECK(vertex < vertex_count,
               "Mesh: woven edge start vertex outside the owner table");
      if (owners[vertex] == UINT16_MAX)
        owners[vertex] = static_cast<uint16_t>(edge_index);
    }
  }

  /** @brief Whether an edge owns its starting vertex's sample.
   * @param edges Directed weave edges.
   * @param owners Owner table indexed by vertex.
   * @param edge_index Index into @p edges.
   * @return True for the first edge starting at that vertex. */
  static bool owns_woven_start_sample(const ArenaVector<Edge> &edges,
                                      const uint16_t *owners,
                                      size_t edge_index) {
    HS_CHECK(edge_index < edges.size(),
             "Mesh: woven owner query edge index out of range");
    return owners[edges[edge_index].u] == edge_index;
  }

  /**
   * @brief Draw using a precomputed edge list (skips face walk + dedup).
   * @tparam W,H Rasterization resolution.
   * @tparam MeshT Mesh type.
   * @tparam PipelineT Pipeline type (defaults to PipelineRef).
   * @param pipeline Render pipeline.
   * @param canvas Target canvas.
   * @param mesh Mesh supplying vertex positions.
   * @param edges Precomputed unique edge list.
   * @param fragment_shader Shader function.
   * @param vertex_shader Optional vertex shader.
   * @param mask Optional dissolve ownership mask (see DissolveMask), keyed on
   *        the edge's endpoint indices; an unowned edge is skipped before any
   *        of its geometry work. Complementary masks split matching key pairs;
   *        different edge lists may still draw different numbers of edges.
   */
  template <int W, int H, typename MeshT, typename PipelineT = PipelineRef>
  static void
  draw(PipelineT &pipeline, Canvas &canvas, const MeshT &mesh,
       const ArenaVector<Edge> &edges, FragmentShaderRef fragment_shader,
       VertexShaderRef vertex_shader = {}, const DissolveMask *mask = nullptr) {
    const ClipRegion &cr = canvas.clip();
    const ClipCutBounds cb = make_clip_cut_bounds<W, H>(cr, cr.x_clip());

    for (size_t ei = 0; ei < edges.size(); ++ei) {
      if (mask && !mask->owns(edges[ei].u, edges[ei].v))
        continue;
      HS_CHECK(edges[ei].u < mesh.vertices.size() &&
                   edges[ei].v < mesh.vertices.size(),
               "Mesh::draw: edge (%d, %d) outside vertex count %d", edges[ei].u,
               edges[ei].v, static_cast<int>(mesh.vertices.size()));

      draw_edge<W, H>(pipeline, canvas, mesh, edges[ei].u, edges[ei].v,
                      static_cast<int>(ei), cb, fragment_shader, vertex_shader);
    }
  }
  /** @brief Captures a mesh's vertex paths for one frame.
   * @tparam W Canvas width.
   * @tparam Stored Capture storage.
   * @tparam MeshT Mesh type.
   * @param motion Vertex captures bound for at least the mesh's vertices.
   * @param mesh Frame-end source vertices.
   * @param geometry Vertex evaluator and path bounds.
   * @param poses World poses by column time, or null without world stages.
   * @param callback_bound Source displacement bound, radians; zero holds the
   *        vertices still.
   * @param world_bound World-stage rotation bound, radians.
   * @details A moving vertex's start is evaluated. Its
   * interpolant is the chord when the chord's error bound, projected at the
   * vertex's least distance from the polar axis, stays within
   * GeometryCallback::capture_error, and otherwise the parabola through its middle
   * position. */
  template <int W, typename Stored, typename MeshT>
  HS_HOT_FLASH_MEMBER static void
  capture_vertices(Spacetime::Worldlines<Stored> &motion, const MeshT &mesh,
                   const GeometryCallback &geometry,
                   const Spacetime::PoseTable *poses, float callback_bound,
                   float world_bound) {
    const size_t count = mesh.vertices.size();
    const bool moving = geometry.evaluate && callback_bound > 0.0f;
    const bool per_vertex = static_cast<bool>(geometry.vertex_path);
    if (moving) {
      motion.begin_frame(count, false);
      for (size_t i = 0; i < count; ++i) {
        Spacetime::count_geometry<
            &Spacetime::GeometryCounters::endpoint_evaluations>();
        motion.capture_end(i, geometry.evaluate(i, 0.0f));
      }
    }
    motion.begin_frame(count, moving);
    const math::RotationMatrix start_pose =
        poses ? poses->at(0) : math::RotationMatrix();
    const math::RotationMatrix end_pose =
        poses ? poses->at(poses->times()) : math::RotationMatrix();
    for (size_t i = 0; i < count; ++i) {
      motion.capture_end(i, mesh.vertices[i]);
      if (!moving)
        continue;
      math::Vector start = motion.start(i), end = mesh.vertices[i];
      if (poses) {
        start = start_pose.apply(start);
        end = end_pose.apply(end);
      }
      const float rho = fminf(sqrtf(start.x * start.x + start.z * start.z),
                              sqrtf(end.x * end.x + end.z * end.z)) -
                        callback_bound - world_bound;
      const float tolerance = rho > 0.0f ? geometry.capture_error *
                                               math::RADIANS_PER_COLUMN<W> * rho
                                         : 0.0f;
      if (motion.choose(i, per_vertex ? geometry.vertex_path(i) : geometry.path,
                        tolerance,
                        false) == Spacetime::Interpolant::QUADRATIC) {
        Spacetime::count_geometry<
            &Spacetime::GeometryCounters::midpoint_evaluations>();
        motion.capture_middle(i, geometry.evaluate(i, 0.5f));
      }
    }
  }

  /** @brief Tests a mesh's convex spherical cap against its swept clip.
   * @tparam W,H Display dimensions.
   * @tparam MeshT,PipelineT Geometry and world-stage types.
   * @param pipeline Rigid world pipeline.
   * @param canvas Destination frame.
   * @param mesh Endpoint vertices.
   * @param motion Source displacement bound in radians.
   * @return Whether the swept mesh can reach the clip. */
  template <int W, int H, typename MeshT, typename PipelineT>
  HS_HOT_FLASH_MEMBER static bool
  column_mesh_visible(PipelineT &pipeline, Canvas &canvas, const MeshT &mesh,
                      float motion) {
    Spacetime::count_geometry<
        &Spacetime::GeometryCounters::column_mesh_culls>();
    if (mesh.vertices.size() == 0)
      return false;
    const auto center = pipeline.world_at(canvas, mesh.vertices[0], 1.0f);
    float nearest = 1.0f;
    for (const auto &vertex : mesh.vertices) {
      nearest = fminf(
          nearest, math::dot(center, pipeline.world_at(canvas, vertex, 1.0f)));
      if (nearest <= 0.0f)
        return true;
    }
    float world_bound = 0.0f;
    if constexpr (requires { pipeline.sweep_arc(); })
      world_bound = pipeline.sweep_arc();
    const float radius =
        math::fast_acos(hs::clamp(nearest, 0.0f, 1.0f)) + CAP_ACOS_PAD +
        motion + world_bound +
        2.0f * (math::RADIANS_PER_COLUMN<W> + 1.0f / math::ROWS_PER_RADIAN<H>);
    if (radius >= math::PI_F * 0.5f)
      return true;
    const bool visible =
        cap_may_touch_clip<H>(canvas.clip(), center, radius, sinf(radius));
    if (!visible)
      Spacetime::count_geometry<
          &Spacetime::GeometryCounters::column_mesh_rejected>();
    return visible;
  }

  /** @brief Plots a chained edge that keeps a short lattice over the frame as
   *         its lattice points.
   * @tparam W,H Canvas dimensions.
   * @tparam BATCHED Routes the edge's samples through one batched point-route call.
   * @tparam Sink Screen sink the point route plots through.
   * @tparam Shade Callable `(s, time)` or `(s)` returning Color4;
   *         the two-argument form takes precedence.
   * @param route Point route prepared for the frame's motion.
   * @param sink Prepared sink.
   * @param canvas Destination canvas.
   * @param starts Unit world endpoints at the frame's start.
   * @param ends Unit world endpoints at the frame's end.
   * @param most Largest lattice plotted as points.
   * @param end_to_start Rigid rotation from frame end to start, when known.
   * @param shade Sample color.
   * @param frame_constant Allows differing endpoint counts, using their maximum.
   * @return Whether the edge was plotted; otherwise the column walk draws it.
   * @details Samples follow fixed arc fractions between their frame endpoints.
   * The frame-constant policy may differ from the column walk's local count.
   * Lattice points before the end vertex are plotted, as in a chained walk. */
  template <int W, int H, bool BATCHED = false, typename Sink, typename Shade>
  HS_HOT_FLASH_MEMBER static bool
  plot_steady_edge(const PointRoute<W, H> &route, Sink &sink, Canvas &canvas,
                   const math::Vector (&starts)[2],
                   const math::Vector (&ends)[2], int most, Shade &&shade,
                   const math::RotationMatrix *end_to_start = nullptr,
                   bool frame_constant = false) {
    GeodesicEdgeSampler arcs[2];
    const int steady = [&]() HS_HOT_INLINE {
      if (most > 0 && frame_constant &&
          EdgeWorldsheet::single_lattice_sample<W, H>(ends[0], ends[1]) &&
          EdgeWorldsheet::single_lattice_sample<W, H>(starts[0], starts[1]))
        return 1;
      return EdgeWorldsheet::steady_lattice_resident<W, H>(
          starts, ends, most, arcs, end_to_start, frame_constant);
    }();
    if (steady == 0)
      return false;
    auto samples = [&](const auto &visit) HS_HOT_INLINE {
      for (int k = 0; k < steady; ++k) {
        const float s = static_cast<float>(k) / static_cast<float>(steady);
        const math::Vector end =
            k == 0 ? ends[0] : EdgeWorldsheet::lattice_point(arcs[1], s);
        auto start = [&]() HS_HOT_INLINE {
          return k == 0         ? starts[0]
                 : end_to_start ? end_to_start->apply(end)
                                : EdgeWorldsheet::lattice_point(arcs[0], s);
        };
        auto plot = [&](auto &color)
                        HS_HOT_INLINE { visit(end, start, color); };
        if constexpr (std::is_invocable_v<Shade &, float, float>) {
          auto color = [&](float time) HS_HOT_INLINE { return shade(s, time); };
          plot(color);
        } else {
          auto color = [&]() HS_HOT_INLINE { return shade(s); };
          plot(color);
        }
      }
    };
    if constexpr (BATCHED)
      route.plot_batch(sink, canvas, samples);
    else
      samples(
          [&](const math::Vector &end, auto &start, auto &color)
              HS_HOT_INLINE { route.plot(sink, canvas, end, start, color); });
    return true;
  }

  /** @brief scratch_arena_a bytes draw_column_edges() binds.
   * @return The walk's endpoint registers and edge frame, aligned. */
  static constexpr size_t column_scratch_a_bytes() {
    return 2 * sizeof(Fragment) + alignof(Fragment) + sizeof(EdgeWorldsheet) +
           alignof(EdgeWorldsheet);
  }

  /** @brief scratch_arena_b bytes draw_column_edges() binds.
   * @param vertices Mesh vertex count.
   * @return The vertices' path captures. */
  static constexpr size_t column_scratch_b_bytes(size_t vertices) {
    return Spacetime::Worldlines<>::storage_bytes(vertices);
  }

  /** @brief A draw's column-walk inputs that stay fixed within a frame.
   * @tparam W,H Canvas dimensions. */
  template <int W, int H> struct ColumnDrawSetup {
    const Spacetime::PoseTable *poses; /**< World poses by column time, or
                                            null without world stages. */
    float sweep;        /**< Rotation bound of the poses, radians. */
    float raster_sweep; /**< Rotation bound the walk pads with, radians. */
    ColumnWalkFrame<W, H> walk; /**< Column window and clip constants. */
  };

  /** @brief Computes a draw's frame-fixed column-walk inputs.
   * @tparam W,H Canvas dimensions.
   * @tparam PipelineT Timed world pipeline type.
   * @param pipeline Timed world pipeline.
   * @param canvas Destination canvas.
   * @param prepared_poses Shared column-time poses for a screen sink.
   * @param prepared_sweep Rotation bound of the shared poses, radians.
   * @return The inputs draw_column_edges() would compute for this draw. */
  template <int W, int H, typename PipelineT>
  HS_HOT_FLASH_MEMBER static ColumnDrawSetup<W, H>
  column_draw_setup(PipelineT &pipeline, Canvas &canvas,
                    const Spacetime::PoseTable *prepared_poses = nullptr,
                    float prepared_sweep = 0.0f) {
    const Spacetime::PoseTable *poses = prepared_poses;
    float sweep = prepared_sweep;
    if constexpr (requires {
                    pipeline.pose_table(canvas);
                    pipeline.sweep_arc();
                  }) {
      if (!poses) {
        poses = pipeline.pose_table(canvas);
        sweep = pipeline.sweep_arc();
      }
    }
    const float raster_sweep =
        prepared_poses ? prepared_sweep
                       : timed_pipeline_ref(pipeline, canvas).sweep_arc();
    return {poses, sweep, raster_sweep, ColumnWalkFrame<W, H>::of(canvas)};
  }

  /** @brief Draws a wireframe through the column-time walk.
   * @tparam W,H Canvas dimensions.
   * @tparam MeshT Mesh storage type.
   * @tparam PipelineT Pipeline whose world stages keep a pose table.
   * @tparam ShaderT Fragment shader type.
   * @param pipeline Timed world pipeline.
   * @param canvas Destination canvas.
   * @param mesh Mesh endpoint positions.
   * @param edges Precomputed unique edges.
   * @param shader Fragment shader.
   * @param geometry Vertex evaluator and path bound.
   * @param callback_bound Maximum callback displacement in radians.
   * @param prepared_poses Shared column-time poses for a screen sink.
   * @param prepared_sweep Rotation bound of the shared poses, radians.
   * @param copy Spatial copy whose source history is recorded.
   * @param age Incoming age shared by the batch samples. */
  template <int W, int H, typename MeshT, typename PipelineT, typename ShaderT>
  HS_HOT_FLASH_MEMBER static void
  draw_column_edges(PipelineT &pipeline, Canvas &canvas, const MeshT &mesh,
                    const ArenaVector<Edge> &edges, ShaderT shader,
                    const GeometryCallback &geometry, float callback_bound,
                    const Spacetime::PoseTable *prepared_poses = nullptr,
                    float prepared_sweep = 0.0f, int copy = 0,
                    float age = 0.0f) {
    draw_column_edges<W, H>(
        pipeline, canvas, mesh, edges, shader, geometry, callback_bound,
        column_draw_setup<W, H>(pipeline, canvas, prepared_poses,
                                prepared_sweep),
        copy, age);
  }

  /** @brief draw_column_edges() with its frame-fixed inputs computed.
   * @tparam W,H Canvas dimensions.
   * @tparam MeshT Mesh storage type.
   * @tparam PipelineT Pipeline whose world stages keep a pose table.
   * @tparam ShaderT Fragment shader type.
   * @param pipeline Timed world pipeline.
   * @param canvas Destination canvas.
   * @param mesh Mesh endpoint positions.
   * @param edges Precomputed unique edges.
   * @param shader Fragment shader.
   * @param geometry Vertex evaluator and path bound.
   * @param callback_bound Maximum callback displacement in radians.
   * @param setup column_draw_setup() of this pipeline and canvas.
   * @param copy Spatial copy whose source history is recorded.
   * @param age Incoming age shared by the batch samples. */
  template <int W, int H, typename MeshT, typename PipelineT, typename ShaderT>
  HS_HOT_FLASH_MEMBER static void
  draw_column_edges(PipelineT &pipeline, Canvas &canvas, const MeshT &mesh,
                    const ArenaVector<Edge> &edges, ShaderT shader,
                    const GeometryCallback &geometry, float callback_bound,
                    const ColumnDrawSetup<W, H> &setup, int copy = 0,
                    float age = 0.0f) {
    if constexpr (!PipelineT::column_taps_ready) {
      ColumnSplatSink<W, H, PipelineT> sink(pipeline);
      draw_column_edges<W, H>(sink, canvas, mesh, edges, shader, geometry,
                              callback_bound, setup, copy, age);
    } else {
      ScratchScope motion_scope(scratch_arena_b);
      Spacetime::Worldlines<> motion;
      motion.bind(scratch_arena_b, mesh.vertices.size());
      const Spacetime::PoseTable *poses = setup.poses;
      capture_vertices<W>(motion, mesh, geometry, poses, callback_bound,
                          setup.sweep);
      ScratchScope edge_storage(scratch_arena_a);
      Fragments points;
      points.bind(scratch_arena_a, 2);
      PipelineRef erased = timed_pipeline_ref(pipeline, canvas);
      erased.select_copy(copy);
      auto timed_shader = [&](const math::Vector &position, Fragment &fragment,
                              float t) HS_HOT_INLINE {
        Spacetime::shade_at_time(shader, t, position, fragment);
      };
      const EdgeBatch batch{.count = edges.size(),
                            .prepare = &prepare_timed_edge,
                            .vertices = mesh.vertices.data(),
                            .motion = motion,
                            .pairs = edges.data(),
                            .chained = geometry.chained,
                            .rigid_lattice = geometry.rigid_lattice,
                            .uniform_color = geometry.uniform_color,
                            .age = age};
      const float raster_sweep = setup.raster_sweep;
      if constexpr (requires { requires PipelineT::any_3d_history; })
        rasterize_recording_column_edges<W, H, {.timed = true}>(
            erased, canvas, points, TimedShaderRef(timed_shader), batch, poses,
            callback_bound + raster_sweep, geometry.source_positions,
            raster_sweep, setup.walk);
      else
        rasterize_column_edges<W, H, {.timed = true}>(
            erased, canvas, points, TimedShaderRef(timed_shader), batch, poses,
            callback_bound + raster_sweep, geometry.source_positions,
            raster_sweep, setup.walk);
    }
  }

  /**
   * @brief Arena-backed column-walk chunks of chained edges.
   * @tparam Capacity Vertex capacity, at least two.
   * @tparam Attributes Per-vertex attribute types, stored in separate arrays.
   * @details The arena storage outlives the chunk and its draw calls.
   */
  template <size_t Capacity, typename... Attributes> class ColumnChunk {
    static_assert(Capacity >= 2 && Capacity <= UINT16_MAX);
    math::Vector *positions;
    std::tuple<Attributes *...> attributes;
    ArenaVector<Edge> edges;
    size_t count = 0;
    int tail_source = -1;
    uint16_t tail_slot = 0;
    uint16_t reserved = 0;

    template <typename Store, typename Flush>
    HS_HOT_INLINE void append(Edge source, const Store &store,
                              const Flush &flush) {
      const size_t next = count + (tail_source == source.u ? 1 : 2);
      HS_AUDIT_CHECK(reserved == 0 || next <= reserved,
                     "column chain exceeds reserved vertices");
      if (next > Capacity)
        flush();
      uint16_t head;
      if (tail_source == source.u) {
        head = tail_slot;
      } else {
        head = static_cast<uint16_t>(count++);
        store(head, source.u);
      }
      tail_slot = static_cast<uint16_t>(count++);
      store(tail_slot, source.v);
      tail_source = source.v;
      edges.push_back({head, tail_slot});
    }

  public:
    /** @brief Allocates the chunk's positions, attributes and edges.
     * @param arena Storage reclaimed by the caller's scratch scope. */
    explicit ColumnChunk(Arena &arena)
        : positions(arena.allocate_n<math::Vector>(Capacity)),
          attributes{arena.allocate_n<Attributes>(Capacity)...},
          edges(arena, Capacity) {}

    /** @brief Accesses a vertex position.
     * @param slot Chunk vertex slot.
     * @return Mutable position. */
    math::Vector &position(size_t slot) { return positions[slot]; }

    /** @brief Accesses one vertex attribute.
     * @tparam I Attribute index.
     * @param slot Chunk vertex slot.
     * @return Mutable attribute. */
    template <size_t I> auto &attribute(size_t slot) {
      return std::get<I>(attributes)[slot];
    }

    /** @brief Reserves a separate chain before clipping or routing its edges.
     * @tparam Flush Callable that draws and empties this chunk.
     * @param vertices Unclipped vertex count, at most Capacity.
     * @param flush Chunk draw operation.
     * @details Reservation uses source vertices, including vertices omitted by
     * clipping or point routing. All chains in the batch must reserve. */
    template <typename Flush>
    HS_HOT_INLINE void reserve_chain(size_t vertices, const Flush &flush) {
      HS_AUDIT_CHECK(vertices <= Capacity);
      HS_AUDIT_CHECK(count <= reserved);
      if (reserved + vertices > Capacity)
        flush();
      reserved += static_cast<uint16_t>(vertices);
      tail_source = -1;
    }

    /** @brief Plots a short steady edge or appends its shared column-walk slots.
     * @tparam W,H Canvas dimensions.
     * @tparam BATCHED Routes the edge's samples through one batched point-route call.
     * @tparam Sink Point-route pipeline type.
     * @tparam Shade Callable `(s, time)` or `(s)` returning Color4;
     *         the two-argument form takes precedence.
     * @tparam Store Callable `(size_t slot, size_t source)` filling vertex data.
     * @tparam Flush Callable that draws and empties this chunk.
     * @param route Prepared point route.
     * @param sink Point-route pipeline.
     * @param canvas Destination canvas.
     * @param source Edge indices in the caller's current chain.
     * @param starts,ends Unit world endpoints at frame start and end.
     * @param most Largest steady lattice plotted through the point route.
     * @param shade Edge sample color.
     * @param store Vertex data writer.
     * @param flush Chunk draw operation.
     * @param end_to_start Known rigid rotation from frame end to start.
     * @param frame_constant Allows differing endpoint counts, using their maximum. */
    template <int W, int H, bool BATCHED = false, typename Sink, typename Shade,
              typename Store, typename Flush>
    HS_HOT_INLINE void
    plot_edge(const PointRoute<W, H> &route, Sink &sink, Canvas &canvas,
              Edge source, const math::Vector (&starts)[2],
              const math::Vector (&ends)[2], int most, const Shade &shade,
              const Store &store, const Flush &flush,
              const math::RotationMatrix *end_to_start = nullptr,
              bool frame_constant = false) {
      if (!plot_steady_edge<W, H, BATCHED>(route, sink, canvas, starts, ends,
                                           most, shade, end_to_start,
                                           frame_constant))
        append(source, store, flush);
    }

    /** @brief Shades and draws the accumulated column edges, then empties them.
     * @tparam W,H Canvas dimensions.
     * @tparam PipelineT Column-walk pipeline type.
     * @tparam Coordinate Callable `(size_t slot) -> float`.
     * @tparam Shade Callable `(size_t head, float coordinate, float time) -> Color4`.
     * @param pipeline Column-walk pipeline.
     * @param canvas Destination canvas.
     * @param setup column_draw_setup() of @p pipeline and @p canvas.
     * @param coordinate Vertex palette coordinate.
     * @param shade Interpolated edge sample color.
     * @param geometry Vertex motion callback and chain flags.
     * @param bound Callback motion bound in radians. */
    template <int W, int H, typename PipelineT, typename Coordinate,
              typename Shade>
    HS_HOT_INLINE void flush(PipelineT &pipeline, Canvas &canvas,
                             const ColumnDrawSetup<W, H> &setup,
                             const Coordinate &coordinate, const Shade &shade,
                             const GeometryCallback &geometry, float bound) {
      flush<W, H>(
          pipeline, canvas, setup,
          [coordinate, shade](size_t head_slot, size_t tail_slot, float s,
                              float time) HS_HOT_INLINE {
            const float head = coordinate(head_slot),
                        tail = coordinate(tail_slot);
            return shade(head_slot, head + (tail - head) * s, time);
          },
          geometry, bound);
    }

    /** @brief Shades each edge from its endpoint slots and draws the chunk.
     * @tparam W,H Canvas dimensions.
     * @tparam PipelineT Column-walk pipeline type.
     * @tparam Shade Callable `(size_t head, size_t tail, float s, float time) -> Color4`.
     * @param pipeline Column-walk pipeline.
     * @param canvas Destination canvas.
     * @param setup column_draw_setup() of @p pipeline and @p canvas.
     * @param shade Edge sample color from endpoint slots and interpolation.
     * @param geometry Vertex motion callback and chain flags.
     * @param bound Callback motion bound in radians. */
    template <int W, int H, typename PipelineT, typename Shade>
    HS_HOT_INLINE void flush(PipelineT &pipeline, Canvas &canvas,
                             const ColumnDrawSetup<W, H> &setup,
                             const Shade &shade,
                             const GeometryCallback &geometry, float bound) {
      reserved = 0;
      if (count == 0)
        return;
      auto shader = [this, shade](const math::Vector &, Fragment &f, float time)
                        HS_HOT_FLASH_MEMBER {
                          const Edge &edge = edges[static_cast<size_t>(f.v2)];
                          f.color = shade(edge.u, edge.v, f.v0, time);
                        };
      draw_column_edges<W, H>(pipeline, canvas, VertexSpan{{positions, count}},
                              edges, shader, geometry, bound, setup);
      count = 0;
      tail_source = -1;
      edges.clear();
    }
  };

  /** @brief Draws a wireframe with its world stages mapped point by point at
   *         column time.
   * @tparam W,H Canvas dimensions.
   * @tparam MeshT Mesh storage type.
   * @tparam PipelineT Rendering pipeline type.
   * @tparam ShaderT Fragment shader type.
   * @param pipeline Timed world pipeline.
   * @param canvas Destination canvas.
   * @param mesh Mesh endpoint positions.
   * @param edges Precomputed unique edges.
   * @param shader Fragment shader.
   * @param geometry Optional vertex evaluator, read exactly at each time. */
  template <int W, int H, typename MeshT, typename PipelineT, typename ShaderT>
  HS_FLASH_MEMBER static void
  draw_forward_columns(PipelineT &pipeline, Canvas &canvas, const MeshT &mesh,
                       const ArenaVector<Edge> &edges, ShaderT shader,
                       const GeometryCallback &geometry) {
    if constexpr (!PipelineT::column_taps_ready) {
      ColumnSplatSink<W, H, PipelineT> sink(pipeline);
      draw_forward_columns<W, H>(sink, canvas, mesh, edges, shader, geometry);
    } else {
      struct Endpoints {
        const MeshT &mesh;
        const ArenaVector<Edge> &edges;
        const GeometryCallback &geometry;

        bool moving() const { return static_cast<bool>(geometry.evaluate); }

        void validate(size_t edge) const {
          const Edge pair = edges[edge];
          HS_CHECK(pair.u < mesh.vertices.size() &&
                       pair.v < mesh.vertices.size(),
                   "forward mesh edge vertex index out of range");
        }

        void operator()(size_t edge, float t, math::Vector &a,
                        math::Vector &b) const {
          auto vertex = [&](size_t i) {
            return geometry.evaluate ? geometry.evaluate(i, t)
                                     : mesh.vertices[i];
          };
          a = vertex(edges[edge].u);
          b = vertex(edges[edge].v);
        }
      };
      const Endpoints endpoints{mesh, edges, geometry};
      draw_forward_edges<W, H>(
          pipeline, canvas, edges.size(), endpoints,
          [&](const math::Vector &position, Fragment &fragment, float t) {
            Spacetime::shade_at_time(shader, t, position, fragment);
          },
          nullptr, geometry.source_positions, geometry.chained);
    }
  }

  /** @brief Draws each spatial copy of a wireframe through the column walk
   *         with swept clip culling for draws without world history.
   * @tparam W,H Canvas dimensions.
   * @tparam MeshT Mesh storage type.
   * @tparam PipelineT Rendering pipeline type.
   * @tparam ShaderT Fragment shader type.
   * @param pipeline Timed world pipeline.
   * @param canvas Destination canvas.
   * @param mesh Mesh endpoint positions.
   * @param edges Precomputed unique edges.
   * @param shader Fragment shader.
   * @param geometry Vertex evaluator and path bound.
   * @param callback_bound Maximum callback displacement in radians.
   * @details World stages that are not rotations, and history recorded under
   * moving world stages for shaders reading world positions, map each sample
   * forward at its column times. */
  template <int W, int H, typename MeshT, typename PipelineT, typename ShaderT>
  HS_HOT_FLASH_MEMBER static void
  draw_columns(PipelineT &pipeline, Canvas &canvas, const MeshT &mesh,
               const ArenaVector<Edge> &edges, ShaderT shader,
               const GeometryCallback &geometry, float callback_bound) {
    if constexpr (PipelineT::table_world_stages) {
      if (PipelineT::any_3d_history ||
          column_mesh_visible<W, H>(pipeline, canvas, mesh, callback_bound))
        draw_column_edges<W, H>(pipeline, canvas, mesh, edges, shader, geometry,
                                callback_bound);
    } else if constexpr (!POSE_WORLD_STAGES<PipelineT>) {
      draw_forward_columns<W, H>(pipeline, canvas, mesh, edges, shader,
                                 geometry);
    } else {
      if constexpr (PipelineT::any_3d_history &&
                    !PipelineT::world_transform_is_identity) {
        if (!geometry.source_positions) {
          draw_forward_columns<W, H>(pipeline, canvas, mesh, edges, shader,
                                     geometry);
          return;
        }
      }
      const int copies = pipeline.copy_count();
      for (int copy = 0; copy < copies; ++copy) {
        pipeline.select_copy(copy);
        if (!PipelineT::any_3d_history &&
            !column_mesh_visible<W, H>(pipeline, canvas, mesh, callback_bound))
          continue;
        ScratchScope poses_scope(scratch_arena_b);
        draw_column_edges<W, H>(
            pipeline, canvas, mesh, edges, shader, geometry, callback_bound,
            column_world_poses<W>(pipeline, canvas, nullptr, scratch_arena_b),
            pipeline.sweep_arc(), copy);
      }
      pipeline.select_copy(0);
    }
  }

  /** @brief Draws a precomputed wireframe at its samples' column times.
   * @tparam W,H Canvas dimensions.
   * @tparam MeshT Mesh storage type.
   * @tparam PipelineT Rendering pipeline type.
   * @tparam ShaderT Fragment shader type.
   * @param pipeline Timed world pipeline.
   * @param canvas Destination canvas.
   * @param mesh Mesh endpoint positions.
   * @param edges Precomputed unique edges.
   * @param shader Fragment shader.
   * @param geometry Optional evaluator indexed by mesh vertex.
   * @param callback_bound Maximum callback displacement in radians.
   * @details Chained geometry leaves each edge's end vertex to the edge it
   * starts; the still draw plots every edge's endpoints. */
  template <int W, int H, typename MeshT, typename PipelineT, typename ShaderT>
  HS_HOT_FLASH_MEMBER static void
  draw_timed(PipelineT &pipeline, Canvas &canvas, const MeshT &mesh,
             const ArenaVector<Edge> &edges, ShaderT shader,
             const GeometryCallback &geometry = {},
             float callback_bound = 0.0f) {
    bool still = false;
    if constexpr (!Spacetime::reads_time<ShaderT, const math::Vector &,
                                         Fragment &>) {
      if constexpr (requires { pipeline.has_temporal_motion; })
        still = !geometry.evaluate && callback_bound == 0.0f &&
                !pipeline.has_temporal_motion;
    }
    if (Spacetime::flat_surface() || still) {
      auto still_shader =
          [&](const math::Vector &p, Fragment &f)
              HS_HOT_INLINE { Spacetime::shade_at_time(shader, 1.0f, p, f); };
      draw<W, H>(pipeline, canvas, mesh, edges,
                 FragmentShaderRef(still_shader));
      return;
    }
    if (edges.size() == 0)
      return;
    draw_columns<W, H>(pipeline, canvas, mesh, edges, shader, geometry,
                       callback_bound);
  }
};

} // namespace Plot
