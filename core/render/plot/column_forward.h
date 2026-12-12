/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <new>
#include <type_traits>
#include <utility>

#include "core/math/periodic.h"
#include "core/memory.h"
#include "core/render/canvas.h"
#include "core/render/placement_binding.h"
#include "core/render/plot/column_geometry.h"
#include "core/render/plot/cull/region.h"
#include "core/render/plot/edge_worldsheet.h"
#include "core/render/plot/raster_config.h"
#include "core/render/shading.h"
#include "core/render/spacetime/crossing.h"
#include "core/render/spacetime/pose_table.h"

/** @file column_forward.h
 * @brief Column-time edges through world stages evaluated point by point. */

namespace Plot {

/** @brief Column-time poses applied ahead of a pipeline, or none. */
struct PoseAhead {
  const Spacetime::PoseTable *poses; ///< Poses, or null.

  /** @brief Binds optional poses.
   * @param poses Poses, or null. */
  PoseAhead(const Spacetime::PoseTable *poses) : poses(poses) {}

  /** @brief A local point after the poses.
   * @param p Unit local point.
   * @param t Frame fraction.
   * @return @p p turned by the pose at @p t, or @p p without poses. */
  HS_HOT_INLINE math::Vector operator()(const math::Vector &p, float t) const {
    return poses ? EdgeWorldsheet::normalize(poses->rotate(p, t)) : p;
  }
};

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

/// Whether a pipeline's leading single-valued stages stretch arcs, so a
/// forward draw prepares them once per column time ahead of the rest.
template <typename PipelineT>
inline constexpr bool HOISTS_PLACEMENT =
    Render::leading_placement_count<PipelineT> > 0 &&
    !decltype(Render::leading_placement(std::declval<PipelineT &>()))::RIGID;

/** @brief Whether an endpoint evaluator's edges stay fixed over the frame.
 * @tparam Endpoints ForwardEdges endpoint evaluator type. */
template <typename Endpoints>
inline constexpr bool STATIC_ENDPOINTS =
    requires { requires Endpoints::STATIC; };

/** @brief Polyline vertices fixed over the frame, as edge endpoints. */
struct StaticPolyline {
  static constexpr bool STATIC = true; ///< Endpoints ignore frame time.
  const math::Vector *vertices;        ///< Nonzero vertices in edge order.
  size_t count;                        ///< Vertex count.

  /** @brief Writes an edge's endpoints.
   * @param edge Edge index; edge i joins vertex i to vertex i + 1, and the
   *        edge from the last vertex closes onto vertex 0.
   * @param a,b Receive the endpoints. */
  HS_HOT_INLINE void operator()(size_t edge, float, math::Vector &a,
                                math::Vector &b) const {
    a = vertices[edge];
    b = vertices[edge + 1 == count ? 0 : edge + 1];
  }
};

/** @brief A source point after the world stages. */
struct ForwardPoint {
  math::Vector world;      ///< Point after the world stages.
  math::PixelCoords pixel; ///< Its projection.
};

/**
 * @brief Draws edges through world stages of any kind by mapping each lattice
 *        sample forward at the time of each column it lands in.
 * @tparam W,H Canvas dimensions.
 * @tparam PipelineT Pipeline whose first screen stage anti-aliases.
 * @tparam Endpoints Callable `(size_t edge, float t, math::Vector &a,
 *         math::Vector &b)` writing an edge's nonzero source endpoints at
 *         frame fraction t.
 * @tparam Ahead Callable `(const math::Vector &local, float t)` placing a
 *         unit local point ahead of the pipeline at frame fraction t.
 * @details At each time an edge is the great-circle arc between its
 * endpoints, carried through the poses ahead of the pipeline and then through
 * the world stages, which need not keep it a great circle. Its samples sit at
 * fixed arc fractions, spaced evenly in screen steps along the mapped arc at
 * the frame's start, middle and end. A column shows the anti-alias taps it
 * holds of each sample evaluated at that column's time, so it shows the
 * forward-mapped frozen geometry of that time. Static endpoints
 * (STATIC_ENDPOINTS) evaluate each edge's local arc and each sample's local
 * point once and map only the placement and world stages per time. An arc
 * end's points mapped at the start, middle and end are reused by the next
 * measurement of the same local points, such as the end's first sample or
 * the start of a chained edge. An optional endpoints.max_displacement(edge)
 * bounds both unit endpoints' distances from their frame-end directions
 * over the entire frame, in radians. The object borrows its arguments.
 */
template <int W, int H, typename PipelineT, typename Endpoints,
          typename Ahead = PoseAhead>
class ForwardEdges {
public:
  /// Largest mapped distance between lattice-measuring knots, screen steps.
  static constexpr float KNOT_STEPS = 2.0f;
  /// Smallest knot interval, as an arc fraction.
  static constexpr float MIN_KNOT = 1.0f / 4096.0f;
  /// Largest knot interval of an edge longer than 4 KNOT_ANGLE, as an arc
  /// fraction.
  static constexpr float MAX_KNOT = 0.125f;
  /// Local arc a knot interval may span when that exceeds MAX_KNOT of the
  /// edge: the rasterizer's base step, with rounding slack, radians.
  static constexpr float KNOT_ANGLE =
      math::RADIANS_PER_COLUMN<W> * (1.0f + 1.0f / 64.0f);
  /// Knot intervals lattice() replays per edge; longer marches repeat.
  static constexpr int KNOT_CACHE = 64;

  /** @brief A knot interval of an edge's mapped arc. */
  struct Knot {
    float from;   ///< Start arc fraction.
    float to;     ///< End arc fraction.
    float length; ///< Longest mapped length, screen steps.
  };

  /** @brief Binds a draw's pipeline and geometry.
   * @param pipeline Pipeline with its spatial copy selected.
   * @param canvas Destination canvas.
   * @param endpoints Source endpoint evaluator.
   * @param ahead Placement applied ahead of the pipeline. */
  ForwardEdges(PipelineT &pipeline, Canvas &canvas, const Endpoints &endpoints,
               Ahead ahead)
      : pipeline(pipeline), canvas(canvas), endpoints(endpoints), ahead(ahead) {
  }

  /** @brief A point of an edge before its placement.
   * @param edge Edge index.
   * @param s Arc fraction in [0, 1].
   * @param t Frame fraction.
   * @return The unit point at @p s on the arc at @p t. */
  math::Vector local(size_t edge, float s, float t) const {
    if constexpr (STATIC_LOCAL) {
      if (edge == held_edge)
        return held.point(s);
    }
    return local_arc(edge, t).point(s);
  }

  /** @brief The largest knot interval of an edge.
   * @param angle The edge's longest local arc over the measured times,
   *        radians.
   * @return The largest of 1, 1/2, 1/4 and MAX_KNOT whose share of
   *         @p angle is at most KNOT_ANGLE, or MAX_KNOT. */
  static float knot_limit(float angle) {
    float limit = 1.0f;
    while (limit > MAX_KNOT && angle * limit > KNOT_ANGLE)
      limit *= 0.5f;
    return limit;
  }

  /** @brief A point of an edge before the world stages.
   * @param edge Edge index.
   * @param s Arc fraction in [0, 1].
   * @param t Frame fraction.
   * @return local() placed at @p t. */
  math::Vector source(size_t edge, float s, float t) const {
    return ahead(local(edge, s, t), t);
  }

  /** @brief A point of an edge after the world stages.
   * @param edge Edge index.
   * @param s Arc fraction in [0, 1].
   * @param t Frame fraction.
   * @return Its world position and projection at @p t. */
  ForwardPoint map(size_t edge, float s, float t) {
    return place(local(edge, s, t), t);
  }

  /** @brief A local point after the placement and the world stages.
   * @param l Unit local point.
   * @param t Frame fraction.
   * @return Its world position and projection at @p t. */
  ForwardPoint place(const math::Vector &l, float t) {
    const math::Vector world = pipeline.world_at(canvas, ahead(l, t), t);
    return {world, math::vector_to_pixel<W, H>(world)};
  }

  /** @brief Screen steps between two mapped points.
   * @param a,b Nearby mapped points.
   * @return Their pixel distance over SCREEN_STEP_PX, kept between their
   *         angle over the equatorial column pitch and over its pole floor. */
  static float steps(const ForwardPoint &a, const ForwardPoint &b) {
    const float dx =
        math::centered_remainder(b.pixel.x - a.pixel.x, static_cast<float>(W));
    const float dy = b.pixel.y - a.pixel.y;
    const float angle = (b.world - a.world).magnitude();
    constexpr float BASE = math::RADIANS_PER_COLUMN<W>;
    return hs::clamp(sqrtf(dx * dx + dy * dy) / SCREEN_STEP_PX, angle / BASE,
                     angle / (BASE * MIN_POLE_SCALE));
  }

  /** @brief Visits an edge's lattice fractions in order.
   * @tparam Visit Callable `(float s)`.
   * @param edge Edge index.
   * @param chained Leaves the end vertex to the next edge.
   * @param visit Receives each sample's arc fraction.
   * @details The mapped arc is measured by knots no more than KNOT_STEPS
   * apart at each measured time and no longer than knot_limit() of the arc,
   * taking each knot interval at its longest.
   * Its length L sets ceil(L) intervals, at most twice
   * rasterize_step_budget(), and fractions follow linearly within a knot
   * interval. The second pass replays knots held by cache_knots() storage
   * when they fit. */
  template <typename Visit>
  void lattice(size_t edge, bool chained, Visit &&visit) {
    float total = 0.0f;
    int stored = 0;
    bool replay = knots != nullptr;
    march(edge, [&](float from, float to, float length) {
      total += length;
      if (stored == KNOT_CACHE)
        replay = false;
      else if (replay)
        knots[stored++] = {from, to, length};
    });
    if (!(total > 0.0f)) {
      visit(0.0f);
      if (!chained)
        visit(1.0f);
      return;
    }
    int count = std::max(1, static_cast<int>(ceilf(total)));
    constexpr int BUDGET = 2 * static_cast<int>(rasterize_step_budget<W>());
    if (count > BUDGET) {
      HS_SCAN_METRIC(hs::g_scan_metrics.plot_backstop_hits++);
      count = BUDGET;
    }
    const int last = chained ? count - 1 : count;
    const float spacing = total / static_cast<float>(count);
    int k = 0;
    float done = 0.0f;
    const auto walk = [&](float from, float to, float length) {
      for (; k <= last && static_cast<float>(k) * spacing <= done + length;
           ++k) {
        const float u = length > 0.0f
                            ? (static_cast<float>(k) * spacing - done) / length
                            : 0.0f;
        visit(k == count ? 1.0f
                         : from + (to - from) * hs::clamp(u, 0.0f, 1.0f));
      }
      done += length;
    };
    if (replay)
      for (int i = 0; i < stored; ++i)
        walk(knots[i].from, knots[i].to, knots[i].length);
    else
      march(edge, walk);
    for (; k <= last; ++k)
      visit(1.0f);
  }

  /** @brief Lends storage that lets lattice() replay an edge's knot
   *         intervals instead of marching the edge again.
   * @param storage KNOT_CACHE knots, or null to march twice. */
  void cache_knots(Knot *storage) { knots = storage; }

  /** @brief A column plot held to be shaded and plotted in time order. */
  struct ColumnPlot {
    math::Vector pos; ///< Position the shader receives.
    math::Vector q;   ///< Point entering the world stages.
    float v0;         ///< Fragment v0.
    float v1;         ///< Fragment v1.
    float v2;         ///< Fragment v2.
    int16_t column;   ///< Plotted column.
    bool record;      ///< Whether history stages record the sample.
  };

  /// Grouping preserves blend order when taps stay in their column.
  static constexpr bool TIME_GROUPS =
      !PipelineT::any_2d_history && !PipelineT::any_3d_history &&
      requires { requires PipelineT::column_taps_local; };
  /// Most column plots held between replays.
  static constexpr int GROUP_CAPACITY = 512;
  /// Fewest held column plots worth grouping.
  static constexpr int MIN_GROUP = 32;

  /**
   * @brief Holds column plots in scratch storage and replays them grouped by
   *        column time, so a shader that prepares per time prepares less.
   * @param arena Scratch arena lending up to half its free bytes, reclaimed
   *        by the caller after the draw.
   * @details Plots of one time replay in their visit order. A pixel takes
   * plots only in its own column, so it receives them in the order of an
   * ungrouped draw. Without room for MIN_GROUP plots, plots are drawn at
   * their visits.
   */
  void group_by_time(Arena &arena)
    requires TIME_GROUPS
  {
    constexpr size_t SLACK = 3 * alignof(std::max_align_t);
    constexpr size_t FIXED = (TIMES + 1) * sizeof(uint16_t) + SLACK;
    constexpr size_t PER_PLOT = sizeof(ColumnPlot) + sizeof(uint16_t);
    const size_t lend = (arena.get_capacity() - arena.get_offset()) / 2;
    const size_t fit = lend > FIXED ? (lend - FIXED) / PER_PLOT : 0;
    const int capacity =
        static_cast<int>(std::min<size_t>(fit, GROUP_CAPACITY));
    if (capacity < MIN_GROUP)
      return;
    plots = arena.allocate_n<ColumnPlot>(static_cast<size_t>(capacity));
    order = arena.allocate_n<uint16_t>(static_cast<size_t>(capacity));
    starts = arena.allocate_n<uint16_t>(TIMES + 1);
    plot_capacity = capacity;
  }

  /** @brief Selects whether an arc end's mapped points at the measured times
   *         are reused for the next arc that measures the same local points.
   * @param reuse Reuse them; on by default. */
  void reuse_end_maps(bool reuse) {
    reuse_ends = reuse;
    forget_ends();
  }

  /** @brief Draws edges at their samples' column times.
   * @tparam Shader Callable `(const math::Vector &position, Fragment &f,
   *         float t)` writing the sample's color.
   * @param count Edge count.
   * @param shader Sample shader.
   * @param source_positions Shades local rather than world positions.
   * @param chained Each edge leaves its end vertex to the next edge.
   * @param age Incoming age of every sample.
   * @details Registers follow the column walk: v0 is the arc fraction, v1
   * the fraction times the frame-end source arc length and v2 the edge index.
   * History stages record each sample in the column holding its left taps. */
  template <typename Shader>
  void draw(size_t count, Shader &&shader, bool source_positions, bool chained,
            float age) {
    forget_ends();
    for (size_t edge = 0; edge < count; ++edge) {
      math::Vector a, b;
      if constexpr (requires { endpoints.validate(edge); })
        endpoints.validate(edge);
      endpoints(edge, 1.0f, a, b);
      const HeldEdge arc = HeldEdge::of(a, b);
      if constexpr (STATIC_LOCAL) {
        held_edge = edge;
        held = arc;
      }
      const float length = arc.arc.total_dist;
      if constexpr (!STATIC_LOCAL) {
        bool moving = !Spacetime::flat_surface();
        if constexpr (requires { endpoints.moving(); })
          moving = moving && endpoints.moving();
        if (moving) {
          draw_moving(edge, chained, arc, shader, source_positions, age);
          continue;
        }
      }
      lattice(edge, chained, [&](float s) {
        const auto sample_at = [&](float t) { return local(edge, s, t); };
        plot_sample(edge, s, length, shader, source_positions, age, sample_at);
      });
    }
    replay(shader, age);
  }

  /** @brief Draws one fixed source vertex at column time.
   * @tparam Shader Sample shader.
   * @param vertex Source point.
   * @param shader Sample shader. */
  template <typename Shader>
  void draw_vertex(const math::Vector &vertex, Shader &shader) {
    forget_ends();
    const auto sample_at = [&](float) { return vertex; };
    plot_sample<true>(0, 0.0f, 0.0f, shader, false, 0.0f, sample_at);
  }

private:
  /// Endpoints are fixed over the frame.
  static constexpr bool STATIC_LOCAL = STATIC_ENDPOINTS<Endpoints>;
  /// Distinct column times.
  static constexpr int TIMES = Spacetime::SamplingSurface<W>::TIMES;

  /** @brief An edge's local arc at one time. */
  struct HeldEdge {
    math::Vector end;          ///< Unit end.
    GeodesicEdgeSampler arc{}; ///< Arc from start to end.

    /** @brief The arc between two endpoints.
     * @param a,b Nonzero endpoints.
     * @return The arc from @p a to @p b, normalized. */
    static HeldEdge of(const math::Vector &a, const math::Vector &b) {
      const math::Vector start = EdgeWorldsheet::normalize(a);
      const math::Vector end = EdgeWorldsheet::normalize(b);
      return {end, EdgeWorldsheet::arc(start, end)};
    }

    /** @brief A point of the arc.
     * @param s Arc fraction in [0, 1].
     * @return The unit point at @p s; the endpoints exactly at 0 and 1. */
    math::Vector point(float s) const {
      return s <= 0.0f   ? arc.v1
             : s >= 1.0f ? end
                         : EdgeWorldsheet::lattice_point(arc, s);
    }
  };

  /** @brief An arc end's mapped points at the measured times. */
  struct MappedEnd {
    math::Vector local[3]; ///< Local point at each measured time.
    ForwardPoint at[3];    ///< Its mapped point at each measured time.
    int first = 3;         ///< First measured time; 3 when empty.
  };

  /** @brief Whether two vectors hold the same bits.
   * @param a,b Vectors.
   * @return Whether every component matches bitwise. */
  static bool same_bits(const math::Vector &a, const math::Vector &b) {
    return std::bit_cast<uint32_t>(a.x) == std::bit_cast<uint32_t>(b.x) &&
           std::bit_cast<uint32_t>(a.y) == std::bit_cast<uint32_t>(b.y) &&
           std::bit_cast<uint32_t>(a.z) == std::bit_cast<uint32_t>(b.z);
  }

  /** @brief Empties the held arc ends. */
  void forget_ends() {
    for (MappedEnd &end : ends)
      end.first = 3;
  }

  /** @brief Places an arc end's local points at the measured times, reusing
   *         a held end with the same local points.
   * @param locals Local point at each measured time.
   * @param first First measured time index.
   * @param slot Held end to replace: 0 for an arc start, 1 for an arc end.
   * @param out Receives the mapped points from @p first. */
  void place_end(const math::Vector (&locals)[3], int first, int slot,
                 ForwardPoint *out) {
    for (const MappedEnd &end : ends) {
      bool same = reuse_ends && end.first == first;
      for (int i = first; same && i < 3; ++i)
        same = same_bits(end.local[i], locals[i]);
      if (same) {
        for (int i = first; i < 3; ++i)
          out[i] = end.at[i];
        hold_end(locals, first, slot, out);
        return;
      }
    }
    for (int i = first; i < 3; ++i)
      out[i] = place(locals[i], 0.5f * static_cast<float>(i));
    hold_end(locals, first, slot, out);
  }

  /** @brief Holds an arc end's mapped points.
   * @param locals Local point at each measured time.
   * @param first First measured time index.
   * @param slot Held end to replace.
   * @param at Mapped points from @p first. */
  void hold_end(const math::Vector (&locals)[3], int first, int slot,
                const ForwardPoint *at) {
    if (!reuse_ends)
      return;
    MappedEnd &end = ends[slot];
    for (int i = first; i < 3; ++i) {
      end.local[i] = locals[i];
      end.at[i] = at[i];
    }
    end.first = first;
  }

  /** @brief An edge's local arc from its endpoints.
   * @param edge Edge index.
   * @param t Frame fraction.
   * @return The arc at @p t. */
  HeldEdge local_arc(size_t edge, float t) const {
    math::Vector a, b;
    endpoints(edge, t, a, b);
    return HeldEdge::of(a, b);
  }

  /** @brief Visits knot intervals of an edge's mapped arc.
   * @tparam OnKnot Callable `(float from, float to, float length)` taking arc
   *         fractions and the interval's longest mapped length, screen steps.
   * @param edge Edge index.
   * @param knot Receives each interval in order.
   * @details The edge's local arcs at the frame's start, middle and end
   * (its end alone on a flat surface) are evaluated once for the march. */
  template <typename OnKnot> void march(size_t edge, OnKnot &&knot) {
    const int first = Spacetime::flat_surface() ? 2 : 0;
    HeldEdge arcs[STATIC_LOCAL ? 1 : 3];
    float angle = 0.0f;
    if constexpr (STATIC_LOCAL) {
      arcs[0] = edge == held_edge ? held : local_arc(edge, 1.0f);
      angle = arcs[0].arc.total_dist;
    } else {
      for (int i = first; i < 3; ++i) {
        arcs[i] = local_arc(edge, 0.5f * static_cast<float>(i));
        angle = fmaxf(angle, arcs[i].arc.total_dist);
      }
    }
    const auto measure = [&](float s, ForwardPoint *out) {
      math::Vector locals[3];
      if constexpr (STATIC_LOCAL) {
        const math::Vector l = arcs[0].point(s);
        for (int i = first; i < 3; ++i)
          locals[i] = l;
      } else {
        for (int i = first; i < 3; ++i)
          locals[i] = arcs[i].point(s);
      }
      if (s == 0.0f || s == 1.0f) {
        place_end(locals, first, s == 0.0f ? 0 : 1, out);
        return;
      }
      for (int i = first; i < 3; ++i)
        out[i] = place(locals[i], 0.5f * static_cast<float>(i));
    };
    ForwardPoint from[3], to[3];
    measure(0.0f, from);
    const float limit = knot_limit(angle);
    float s = 0.0f, step = limit;
    while (s < 1.0f) {
      const float next = fminf(1.0f, s + step);
      measure(next, to);
      float length = 0.0f;
      for (int i = first; i < 3; ++i)
        length = fmaxf(length, steps(from[i], to[i]));
      if (length > KNOT_STEPS && step > MIN_KNOT) {
        step *= 0.5f;
        continue;
      }
      knot(s, next, length);
      for (int i = first; i < 3; ++i)
        from[i] = to[i];
      s = next;
      if (length < 0.5f * KNOT_STEPS)
        step = fminf(2.0f * step, limit);
    }
  }

  /** @brief Draws a moving edge in lattice order, checking every active time.
   * @param edge Edge index.
   * @param chained Leaves the last vertex to the next edge.
   * @param last Frame-end source arc.
   * @param shader Sample shader.
   * @param source_positions Shades local positions.
   * @param age Incoming age.
   * @details Motion can leave the measured span between captures. Cache the
   * local arcs for one edge if they fit in half the remaining scratch space.
   * Otherwise evaluate them on demand in the same order. */
  template <typename Shader>
  void draw_moving(size_t edge, bool chained, const HeldEdge &last,
                   Shader &shader, bool source_positions, float age) {
    struct TimedArc {
      int index;
      HeldEdge local;
    };
    ScratchScope scope(scratch_arena_b);
    const size_t lend =
        (scratch_arena_b.get_capacity() - scratch_arena_b.get_offset()) / 2;
    TimedArc *times = nullptr;
    int count = 0;
    const auto &clip = canvas.render_x_clip();
    if (sizeof(TimedArc) * TIMES + alignof(TimedArc) <= lend) {
      times = scratch_arena_b.allocate_n<TimedArc>(TIMES);
      constexpr float PAD = math::RADIANS_PER_COLUMN<W> + 0.01f;
      constexpr bool HAS_BOUND = requires { endpoints.max_displacement(edge); };
      [[maybe_unused]] float bound = 0.0f;
      if constexpr (HAS_BOUND)
        bound = PAD + endpoints.max_displacement(edge);
      for (int i = 0; i < TIMES; ++i) {
        if (clip.clipped(i) && clip.clipped(i + TIMES))
          continue;
        const float t = Spacetime::SamplingSurface<W>::time(i);
        math::Vector a, b;
        if constexpr (std::is_same_v<Ahead, PoseAhead> &&
                      !PipelineT::has_world_stage && W % 4 == 0) {
          if (!ahead.poses) {
            // Both arms share a meridian plane. A minor arc stays on the
            // same side if both ends clear it by the tap width. Allow
            // 0.01 for fast_atan2 (~0.0038 rad) and interpolation error.
            using LUT = math::TrigLUT<W, H>;
            if (!LUT::initialized)
              LUT::init();
            const auto side = [i](const math::Vector &v) {
              return v.x * LUT::sin_theta[i] - v.z * LUT::cos_theta(i);
            };
            if constexpr (HAS_BOUND) {
              const float u = side(last.arc.v1), v = side(last.end);
              if ((u > bound && v > bound) || (u < -bound && v < -bound))
                continue;
            }
            endpoints(edge, t, a, b);
            // Scale the margin for unnormalized inputs. Keep obtuse arcs
            // on the exact path, including ambiguous antipodal endpoints.
            const float u = side(a), v = side(b);
            if (u * v > 0 && u * u > PAD * PAD * math::dot(a, a) &&
                v * v > PAD * PAD * math::dot(b, b) && math::dot(a, b) >= 0)
              continue;
          } else
            endpoints(edge, t, a, b);
        } else
          endpoints(edge, t, a, b);
        times[count++] = {i, HeldEdge::of(a, b)};
      }
    }
    lattice(edge, chained, [&](float s) {
      for (int j = 0; j < (times ? count : TIMES); ++j) {
        const int i = times ? times[j].index : j;
        if (!times && clip.clipped(i) && clip.clipped(i + TIMES))
          continue;
        const float t = Spacetime::SamplingSurface<W>::time(i);
        const math::Vector l =
            times ? times[j].local.point(s) : local(edge, s, t);
        const math::Vector q = ahead(l, t);
        const math::Vector world = pipeline.world_at(canvas, q, t);
        const int left = static_cast<int>(math::vector_to_column<W>(world));
        const int right = math::fast_wrap(left + 1, W);
        for (const int column : {left, right})
          if ((column == i || column == i + TIMES) && !clip.clipped(column))
            emit<false>(edge, s, last.arc.total_dist, shader, source_positions,
                        age, l, q, world, t, column, column == left);
      }
    });
  }

  /** @brief Plots a fixed source point at the times of its projected taps.
   * @tparam Vertex Standalone vertex with tap-gated history.
   * @tparam Shader,SampleAt Sample shader and source-point evaluator.
   * @param edge Edge index.
   * @param s Arc fraction.
   * @param length Frame-end source arc length, radians.
   * @param shader Sample shader.
   * @param source_positions Shades local rather than world positions.
   * @param age Incoming age.
   * @param sample_at Source position at a frame fraction.
   * @details Uses the projected placement span padded by its measured bend. */
  template <bool Vertex = false, typename Shader, typename SampleAt>
  void plot_sample(size_t edge, float s, float length, Shader &shader,
                   bool source_positions, float age,
                   const SampleAt &sample_at) {
    if (Spacetime::flat_surface()) {
      const math::Vector l = sample_at(1.0f);
      const math::Vector q = ahead(l, 1.0f);
      emit<Vertex>(edge, s, length, shader, source_positions, age, l, q,
                   pipeline.world_at(canvas, q, 1.0f), 1.0f, -1, true);
      return;
    }
    ForwardPoint frame[3];
    const math::Vector fixed = sample_at(1.0f);
    const math::Vector locals[3] = {fixed, fixed, fixed};
    if (s == 0.0f || s == 1.0f)
      place_end(locals, 0, s == 0.0f ? 0 : 1, frame);
    else
      for (int i = 0; i < 3; ++i)
        frame[i] = place(locals[i], 0.5f * static_cast<float>(i));
    const ForwardPoint &start = frame[0];
    const ForwardPoint &middle = frame[1];
    const ForwardPoint &end = frame[2];
    constexpr float WIDTH = static_cast<float>(W);
    const float x2 = end.pixel.x;
    const float x0 = x2 + math::centered_remainder(start.pixel.x - x2, WIDTH);
    const float x1 = x2 + math::centered_remainder(middle.pixel.x - x2, WIDTH);
    const auto approach = Spacetime::closest_horizontal_approach(
        start.world, end.world.x - start.world.x, end.world.z - start.world.z);
    const float dx = middle.world.x - 0.5f * (start.world.x + end.world.x);
    const float dz = middle.world.z - 0.5f * (start.world.z + end.world.z);
    const float pad2 = dx * dx + dz * dz;
    const float bend = !(pad2 < approach.distance2)
                           ? WIDTH
                           : fmaxf(fabsf(x1 - 0.5f * (x0 + x2)),
                                   asinf(sqrtf(pad2 / approach.distance2)) /
                                       math::RADIANS_PER_COLUMN<W>);
    const int low =
        static_cast<int>(floorf(fminf(fminf(x0, x1), x2) - bend)) - 1;
    const int high =
        static_cast<int>(floorf(fmaxf(fmaxf(x0, x1), x2) + bend)) + 1;
    int first = ((low % W) + W) % W;
    int count = high - low + 1;
    if (count >= W) {
      first = 0;
      count = W;
    }
    const bool descending =
        last_column >= 0 &&
        fabsf(math::centered_remainder(
            static_cast<float>(first + count - 1 - last_column), WIDTH)) <
            fabsf(math::centered_remainder(
                static_cast<float>(first - last_column), WIDTH));
    for_each_render_column<W>(
        canvas, first, count,
        [&](int, int column, float t) {
          const math::Vector &l = fixed;
          const math::Vector q = ahead(l, t);
          const math::Vector world = pipeline.world_at(canvas, q, t);
          const int left = static_cast<int>(math::vector_to_column<W>(world));
          if (column != left && column != math::fast_wrap(left + 1, W))
            return;
          emit<Vertex>(edge, s, length, shader, source_positions, age, l, q,
                       world, t, column, column == left);
          last_column = column;
        },
        descending);
  }

  /** @brief Shades a sample and plots its world-stage output, or holds a
   *         column plot for replay.
   * @tparam Vertex Standalone vertex with tap-gated history.
   * @tparam Shader Sample shader type.
   * @param edge,s,length Edge, arc fraction and frame-end source length.
   * @param shader Sample shader.
   * @param source_positions Shades @p l rather than @p world.
   * @param age Incoming age.
   * @param l Local point.
   * @param q Source point, @p l placed.
   * @param world Its world position.
   * @param t Frame fraction.
   * @param column Column whose taps are plotted, or -1 for every tap.
   * @param record Whether history stages record the sample. */
  template <bool Vertex, typename Shader>
  void emit(size_t edge, float s, float length, Shader &shader,
            bool source_positions, float age, const math::Vector &l,
            const math::Vector &q, const math::Vector &world, float t,
            int column, bool record) {
    const float v0 = length > 0.0f ? s : 0.0f;
    ColumnPlot plot{source_positions ? l : world,
                    q,
                    v0,
                    v0 * length,
                    static_cast<float>(edge),
                    static_cast<int16_t>(column),
                    record};
    if constexpr (TIME_GROUPS && !Vertex) {
      if (column >= 0 && plot_capacity > 0) {
        plots[held_plots++] = plot;
        if (held_plots == plot_capacity)
          replay(shader, age);
        return;
      }
    }
    shade_plot<Vertex>(plot, shader, age, t);
  }

  /** @brief Shades and plots the held column plots, grouped by time.
   * @tparam Shader Sample shader type.
   * @param shader Sample shader.
   * @param age Incoming age. */
  template <typename Shader> void replay(Shader &shader, float age) {
    if (!TIME_GROUPS || held_plots == 0)
      return;
    using Surface = Spacetime::SamplingSurface<W>;
    std::fill_n(starts, TIMES + 1, uint16_t{0});
    for (int i = 0; i < held_plots; ++i)
      ++starts[Surface::index(plots[i].column) + 1];
    for (int k = 0; k < TIMES; ++k)
      starts[k + 1] = static_cast<uint16_t>(starts[k + 1] + starts[k]);
    for (int i = 0; i < held_plots; ++i)
      order[starts[Surface::index(plots[i].column)]++] =
          static_cast<uint16_t>(i);
    for (int i = 0; i < held_plots; ++i) {
      const ColumnPlot &plot = plots[order[i]];
      shade_plot(plot, shader, age, Surface::time(plot.column));
    }
    held_plots = 0;
  }

  /** @brief Shades a sample and plots its world-stage output.
   * @tparam Vertex Standalone vertex with tap-gated history.
   * @tparam Shader Sample shader type.
   * @param plot Sample, its registers and its column, or -1 for every tap.
   * @param shader Sample shader.
   * @param age Incoming age.
   * @param t Frame fraction. */
  template <bool Vertex = false, typename Shader>
  void shade_plot(const ColumnPlot &plot, Shader &shader, float age, float t) {
    const int column = plot.column;
    Fragment f;
    f.v0 = plot.v0;
    f.v1 = plot.v1;
    f.v2 = plot.v2;
    f.age = age;
    f.pos = plot.pos;
    shader(f.pos, f, t);
    if constexpr (Vertex) {
      if (!(f.color.alpha > 0.0f))
        return;
    }
    [[maybe_unused]] bool emitted = false;
    pipeline.world_sample_at(
        canvas, plot.q, f.color.color, f.age, f.color.alpha, t,
        plot.record && !Vertex,
        [&](const math::Vector &v, const Pixel &c, float sample_age,
            float alpha) {
          if constexpr (Vertex)
            emitted = true;
          const math::PixelCoords p = math::vector_to_pixel<W, H>(v);
          if (column < 0)
            pipeline.plot_projected_at(canvas, p, c, sample_age, alpha, t);
          else
            pipeline.plot_column_at(canvas, p, column, c, sample_age, alpha, t);
        });
    if constexpr (Vertex)
      if (emitted && plot.record)
        pipeline.record_world_sample(canvas, plot.q, f.age, t);
  }

  PipelineT &pipeline;         ///< Destination pipeline.
  Canvas &canvas;              ///< Destination canvas.
  const Endpoints &endpoints;  ///< Source endpoint evaluator.
  Ahead ahead;                 ///< Placement ahead of the pipeline.
  size_t held_edge = SIZE_MAX; ///< Static edge index, or none.
  HeldEdge held;               ///< Static edge draw() is walking.
  Knot *knots = nullptr;       ///< Knot replay storage, or none.
  MappedEnd ends[2];           ///< Held arc start and end.
  ColumnPlot *plots = nullptr; ///< Held column plots, or none.
  uint16_t *order = nullptr;   ///< Replay order of the held plots.
  uint16_t *starts = nullptr;  ///< First replay slot of each time.
  int plot_capacity = 0;       ///< Plots storage holds; 0 plots at visits.
  int held_plots = 0;          ///< Column plots awaiting replay.
  bool reuse_ends = true;      ///< Arc ends reuse held mapped points.
  int last_column = -1;        ///< Column of the last column emit, or none.
};

/** @brief Draws edges placed ahead of a pipeline's world stages, mapped point
 *         by point at column time, once per spatial copy.
 * @tparam W,H Canvas dimensions.
 * @tparam PipelineT Pipeline whose first screen stage anti-aliases.
 * @tparam Endpoints,Shader,Ahead ForwardEdges endpoint, sample and placement
 *         callables.
 * @param pipeline Pipeline.
 * @param canvas Destination canvas.
 * @param count Edge count.
 * @param endpoints Local endpoint evaluator.
 * @param shader Sample shader.
 * @param ahead Placement applied ahead of the pipeline.
 * @param source_positions Shades local rather than world positions.
 * @param chained Each edge leaves its end vertex to the next edge.
 * @param age Incoming age of every sample.
 * @tparam GROUP_TIMES Groups history-free plots with column-local taps.
 * @details Under HOISTS_PLACEMENT the pipeline's leading placement is
 * prepared once per column time, composed after @p ahead, and the draw plots
 * into the stages after it. */
template <int W, int H, bool GROUP_TIMES = false, typename PipelineT,
          typename Endpoints, typename Shader, typename Ahead>
HS_FLASH_MEMBER void draw_edges_ahead(PipelineT &pipeline, Canvas &canvas,
                                      size_t count, const Endpoints &endpoints,
                                      Shader &&shader, const Ahead &ahead,
                                      bool source_positions, bool chained,
                                      float age = 0.0f) {
  static_assert(PipelineT::column_taps_ready,
                "forward-mapped edges plot column taps");
  if constexpr (HOISTS_PLACEMENT<PipelineT>) {
    const auto placement = Render::leading_placement(pipeline);
    ScratchScope scope(scratch_arena_b);
    const PlacementTimes<W, std::remove_const_t<decltype(placement)>> times(
        placement, scratch_arena_b);
    const auto placed = [&ahead, &times](const math::Vector &local, float t) {
      return times(ahead(local, t), t);
    };
    draw_edges_ahead<W, H, GROUP_TIMES>(Render::placement_suffix(pipeline),
                                        canvas, count, endpoints, shader,
                                        placed, source_positions, chained, age);
  } else {
    using Forward = ForwardEdges<W, H, PipelineT, Endpoints, Ahead>;
    Forward forward(pipeline, canvas, endpoints, ahead);
    ScratchScope scope(scratch_arena_b);
    forward.cache_knots(scratch_arena_b.allocate_n<typename Forward::Knot>(
        Forward::KNOT_CACHE));
    ScratchScope group_scope(scratch_arena_a);
    if constexpr (GROUP_TIMES && Forward::TIME_GROUPS)
      forward.group_by_time(scratch_arena_a);
    const int copies = pipeline.copy_count();
    for (int copy = 0; copy < copies; ++copy) {
      pipeline.select_copy(copy);
      forward.draw(count, shader, source_positions, chained, age);
    }
    pipeline.select_copy(0);
  }
}

/** @brief Draws edges through a pipeline's world stages, mapped point by point
 *         at column time, once per spatial copy.
 * @tparam W,H Canvas dimensions.
 * @tparam PipelineT Pipeline whose first screen stage anti-aliases.
 * @tparam Endpoints,Shader ForwardEdges endpoint and sample callables.
 * @param pipeline Pipeline.
 * @param canvas Destination canvas.
 * @param count Edge count.
 * @param endpoints Source endpoint evaluator.
 * @param shader Sample shader.
 * @param poses Poses applied ahead of the pipeline, or null.
 * @param source_positions Shades positions before the poses rather than world
 *        positions.
 * @param chained Each edge leaves its end vertex to the next edge.
 * @param age Incoming age of every sample. */
template <int W, int H, typename PipelineT, typename Endpoints, typename Shader>
HS_HOT_INLINE void
draw_forward_edges(PipelineT &pipeline, Canvas &canvas, size_t count,
                   const Endpoints &endpoints, Shader &&shader,
                   const Spacetime::PoseTable *poses, bool source_positions,
                   bool chained, float age = 0.0f) {
  draw_edges_ahead<W, H>(pipeline, canvas, count, endpoints, shader,
                         PoseAhead(poses), source_positions, chained, age);
}

/** @brief Plots a fixed vertex at column time for each spatial copy.
 * @tparam W,H Canvas dimensions.
 * @tparam PipelineT Pipeline that can plot column taps.
 * @tparam Shader Sample shader.
 * @param pipeline Pipeline.
 * @param canvas Destination canvas.
 * @param vertex Source point.
 * @param shader Sample shader. */
template <int W, int H, typename PipelineT, typename Shader>
void draw_forward_vertex(PipelineT &pipeline, Canvas &canvas,
                         const math::Vector &vertex, Shader &&shader) {
  static_assert(PipelineT::column_taps_ready,
                "forward-mapped vertices plot column taps");
  const StaticPolyline endpoints{&vertex, 1};
  ForwardEdges<W, H, PipelineT, StaticPolyline, PoseAhead> forward(
      pipeline, canvas, endpoints, PoseAhead(nullptr));
  const int copies = pipeline.copy_count();
  for (int copy = 0; copy < copies; ++copy) {
    pipeline.select_copy(copy);
    forward.draw_vertex(vertex, shader);
  }
  pipeline.select_copy(0);
}

} // namespace Plot
