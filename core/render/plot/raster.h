/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
#include <type_traits>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <concepts>
#include <span>
#include <limits>
#include <optional>
#include "core/math/geometry.h"
#include "core/render/shading.h"
#include "core/render/clip.h"
#include "core/render/canvas.h"
#include "core/render/filter/screen_anti_alias.h"
#include "core/engine/concepts.h"
#include "core/memory.h"
#include "core/render/plot/cull.h"
#include "core/render/spacetime/crossing.h"
#include "core/render/spacetime/pose_table.h"
#include "core/render/spacetime/swept_bound.h"
#include "core/render/spacetime/worldlines.h"
#include "core/render/plot/raster_config.h"
#include "core/render/plot/raster_walk.h"

/**
 * @file raster.h
 * @brief rasterize(): the adaptive sub-stepping walk that turns a fragment
 * polyline into plotted samples.
 */

namespace Plot {

HS_O3_BEGIN

/**
 * @brief True when a balanced walk may take its next step from a position-only
 * sample, reusing the current step.
 * @return Whether the next sample may be position-only.
 * @param sample Full sample just taken.
 * @param step Default-density step at @p sample.
 * @param previous_step Default-density step at the previous full sample.
 * @param previous_tangent Tangent at the previous full sample.
 * @param base_step Equatorial step 2π/W.
 * @details Requires a sample away from the poles, a step clear of the pole
 * floor and below the reuse ceiling, and a tangent and step that have barely
 * changed since the previous full sample.
 */
HS_HOT_INLINE inline bool can_reuse_step(const SamplePT &sample, float step,
                                         float previous_step,
                                         const math::Vector &previous_tangent,
                                         float base_step) {
  const float sin2 = 1.0f - sample.pos.y * sample.pos.y;
  return sin2 > BALANCED_REUSE_MIN_SIN2 &&
         step > base_step * MIN_POLE_SCALE * BALANCED_POLE_GUARD_SCALE &&
         step < base_step * BALANCED_REUSE_MAX_STEP_SCALE &&
         math::dot(sample.tan, previous_tangent) >
             BALANCED_REUSE_MIN_TANGENT_DOT &&
         fabsf(step - previous_step) < step * BALANCED_REUSE_STEP_TOLERANCE;
}

/**
 * @brief Arc-fraction window inside which rasterize shades and plots samples.
 * @details A window that does not narrow [0, 1] admits every sample. A window
 * ending at or past t = 1 admits every sample through the segment end.
 */
class PlotWindow {
public:
  /**
   * @param t_start Lower bound, RasterOptions::plot_t_start.
   * @param t_end Upper bound, RasterOptions::plot_t_end.
   */
  PlotWindow(float t_start, float t_end)
      : start(t_start),
        hi(t_end < 1.0f ? t_end : std::numeric_limits<float>::infinity()),
        active(t_start > 0.0f || t_end < 1.0f),
        start_vertex(!active || (start <= 0.0f && hi >= 0.0f)),
        end_vertex(!active || (start <= 1.0f && hi >= 1.0f)) {}

  /**
   * @brief True when the window narrows [0, 1].
   * @return Whether the window is active.
   */
  HS_HOT_INLINE bool is_active() const { return active; }
  /**
   * @brief True when a sample at @p t is plotted.
   * @param t Arc fraction.
   * @return Whether @p t lies in the window.
   */
  HS_HOT_INLINE bool contains(float t) const {
    return !active || (t >= start && t <= hi);
  }
  /**
   * @brief True when a sample at @p t lies strictly outside an active window.
   * @param t Arc fraction.
   * @return Whether @p t is excluded.
   */
  HS_HOT_INLINE bool excludes(float t) const {
    return active && (t < start || t > hi);
  }
  /**
   * @brief True when the segment's start vertex, t = 0, is plotted.
   * @return Whether t = 0 lies in the window.
   */
  HS_HOT_INLINE bool plots_start() const { return start_vertex; }
  /**
   * @brief True when the segment's end vertex, t = 1, is plotted.
   * @return Whether t = 1 lies in the window.
   */
  HS_HOT_INLINE bool plots_end() const { return end_vertex; }
  /**
   * @brief True when the window opens at or before t = 0.
   * @return Whether the window has no effective lower bound.
   */
  HS_HOT_INLINE bool opens_at_start() const { return !active || start <= 0.0f; }
  /**
   * @brief True when the window closes at or past t = 1.
   * @return Whether the window has no effective upper bound.
   */
  HS_HOT_INLINE bool closes_at_end() const { return !active || hi >= 1.0f; }
  /**
   * @brief True when vertex @p k of a one-dot edge falls outside the window.
   * @param k Vertex index: 0 for the start, 1 for the end.
   * @return Whether the vertex is skipped.
   */
  HS_HOT_INLINE bool skips_vertex(size_t k) const {
    return active && ((k == 0 && !plots_start()) || (k == 1 && !plots_end()));
  }

private:
  float start;
  float hi;
  bool active;
  bool start_vertex;
  bool end_vertex;
};

/**
 * @brief Shades and plots a segment endpoint.
 * @tparam INTERP Copy @p vertex's registers into the sample.
 * @param pipeline Pipeline that plots the endpoint.
 * @param canvas Target canvas.
 * @param fragment_shader Fragment shader.
 * @param arc_uv Planar v0/v1 stamp.
 * @param vertex Endpoint control point.
 * @param arc Arc from the segment start to @p vertex.
 * @param alpha_scale Balanced-sampling step ratio; none plots the shaded alpha.
 */
template <bool INTERP, typename PipelineT, typename FragmentShaderT,
          typename StampT>
HS_HOT_INLINE inline void
plot_vertex(PipelineT &pipeline, Canvas &canvas,
            FragmentShaderT &fragment_shader, const StampT &arc_uv,
            const Fragment &vertex, float arc,
            std::optional<float> alpha_scale = std::nullopt) {
  Fragment f;
  seed_fragment<INTERP>(f, vertex);
  arc_uv.stamp(f, arc);
  shade_and_plot(pipeline, canvas, fragment_shader, vertex.pos, f, alpha_scale);
}

/**
 * @brief State of a single-pass adaptive walk along one segment: each sample
 * is plotted as soon as it is taken.
 * @tparam Cfg Rasterizer configuration.
 */
template <RasterConfig Cfg> struct SinglePassWalk {
  /** Cfg selects a sampling policy other than DEFAULT. */
  static constexpr bool NON_DEFAULT_POLICY =
      Cfg.sampling_policy != RasterSamplingPolicy::DEFAULT;
  /** Samples interpolate the endpoints' registers. */
  static constexpr bool INTERPOLATE_REGISTERS = Cfg.interpolate_registers;

  /** Segment arc. */
  float total_dist;
  /** Equatorial step 2π/W. */
  float base_step;
  /** Balanced sampling is selected. */
  bool balanced;
  /** Sample at current_t; position-only after a reused step. */
  SamplePT smp;
  /** Arc walked so far. */
  float current_dist = 0.0f;
  /** Arc fraction of current_dist. */
  float current_t = 0.0f;
  /** Step to the next sample, after the balanced stretch and backstop. */
  float desired_step;
  /** Default-density step at the last full sample. */
  float default_desired_step;
  /** Default-density step at the previous full sample. */
  float previous_full_step;
  /** Tangent at the previous full sample. */
  math::Vector previous_full_tangent;
  /** The next step reuses desired_step from a position-only sample. */
  bool reuse_step = false;
  /** Samples taken. */
  size_t step_count = 0;
  /** Step multiplier set once the walk exhausts its step budget. */
  float backstop_stretch = 1.0f;
  /**
   * Arc from the last plotted sample to the segment end; the terminal step is
   * the remainder, not the stretched desired_step.
   */
  float endpoint_gap;

  /**
   * @param first Full sample at t = 0.
   * @param first_step Default-density step at @p first.
   * @param total_dist Segment arc.
   * @param base_step Equatorial step 2π/W.
   * @param balanced Balanced sampling is selected.
   */
  HS_HOT_INLINE SinglePassWalk(const SamplePT &first, float first_step,
                               float total_dist, float base_step, bool balanced)
      : total_dist(total_dist), base_step(base_step), balanced(balanced),
        smp(first), desired_step(first_step), default_desired_step(first_step),
        previous_full_step(first_step), previous_full_tangent(first.tan),
        endpoint_gap(total_dist) {
    if constexpr (NON_DEFAULT_POLICY) {
      if (balanced)
        desired_step = balanced_step(first_step, base_step);
    }
  }

  /**
   * @brief True while the walk has not reached the segment end.
   * @return Whether current_dist is short of total_dist.
   */
  HS_HOT_INLINE bool unfinished() const { return current_dist < total_dist; }

  /**
   * @brief Writes the unit position of smp to @p p; direct plotting requires
   * unit fragment positions.
   * @param p Output position.
   * @param sample Segment sampler.
   */
  template <typename SampleT>
  HS_HOT_INLINE void unit_position(math::Vector &p, SampleT &sample) const {
    constexpr bool NEWTON_UNIT_SAMPLER =
        requires { std::remove_cvref_t<SampleT>::NEWTON_UNIT; };
    if constexpr (Cfg.open_geodesic || NEWTON_UNIT_SAMPLER) {
      HS_PLOT_COUNT(normalizations);
      p = newton_unit(smp.pos);
    } else if constexpr (NON_DEFAULT_POLICY &&
                         requires { sample.one_pass(current_t); }) {
      // Balanced walks use the Newton step, default-density walks the
      // exact normalize; the two can plot different rows.
      HS_PLOT_COUNT(normalizations);
      if (balanced) {
        p = newton_unit(smp.pos);
      } else {
        p = smp.pos.normalized();
      }
    } else {
      HS_PLOT_COUNT(normalizations);
      p = smp.pos.normalized();
    }
  }

  /**
   * @brief Shades and plots the sample at @p p.
   * @param pipeline Pipeline that plots the sample.
   * @param canvas Target canvas.
   * @param fragment_shader Fragment shader.
   * @param arc_uv Planar v0/v1 stamp.
   * @param curr Segment start.
   * @param next Segment end.
   * @param p Unit sample position.
   */
  template <typename PipelineT, typename FragmentShaderT, typename StampT>
  HS_HOT_INLINE void plot_sample(PipelineT &pipeline, Canvas &canvas,
                                 FragmentShaderT &fragment_shader,
                                 const StampT &arc_uv, const Fragment &curr,
                                 const Fragment &next,
                                 const math::Vector &p) const {
    Fragment f;
    lerp_fragment<INTERPOLATE_REGISTERS>(f, curr, next, current_t, p);
    arc_uv.stamp(f, current_dist);
    std::optional<float> alpha_scale;
    if constexpr (NON_DEFAULT_POLICY) {
      if (balanced)
        alpha_scale = desired_step / default_desired_step;
    }
    shade_and_plot(pipeline, canvas, fragment_shader, p, f, alpha_scale);
  }

  /**
   * @brief Counts the sample just taken against the step budget.
   * @param max_steps Step budget.
   * @return True when the walk must stop, leaving the segment's tail
   *         unplotted.
   * @details Exhausting the budget once stretches every later step to fit the
   * rest of the segment, as the two-pass replay does; exhausting it twice
   * stops the walk.
   */
  HS_HOT_INLINE bool note_backstop(size_t max_steps) {
    if (++step_count >= max_steps) {
      if (backstop_stretch == 1.0f) {
        HS_PLOT_COUNT(backstops);
        HS_SCAN_METRIC(hs::g_scan_metrics.plot_backstop_hits++);
        backstop_stretch = total_dist / current_dist;
      } else if (step_count >= 2 * max_steps) {
        endpoint_gap = total_dist - current_dist;
        return true;
      }
    }
    return false;
  }

  /**
   * @brief Moves the walk one desired_step along the segment.
   * @return True when the walk is still short of the segment end.
   */
  HS_HOT_INLINE bool advance() {
    advance_distance(current_dist, total_dist, desired_step, endpoint_gap);
    return current_dist < total_dist;
  }

  /**
   * @brief Samples the segment at the new current_dist and sets the next step.
   * @param sample Segment sampler.
   * @param planar_arc_interval Monotonic planar sampler cursor.
   * @param adaptive_sample Takes a full sample at an arc fraction.
   * @param adaptive_step Default-density step at a full sample.
   * @param world_identity The pipeline has no world-space transform.
   * @details A balanced walk whose step barely changed takes the next sample
   * position-only and reuses the step.
   */
  template <typename SampleT, typename AdaptiveSampleT, typename AdaptiveStepT>
  HS_HOT_INLINE void resample(SampleT &sample, int &planar_arc_interval,
                              AdaptiveSampleT &adaptive_sample,
                              AdaptiveStepT &adaptive_step,
                              bool world_identity) {
    current_t = current_dist / total_dist;
    HS_PLOT_COUNT(sim_samples);
    if constexpr (NON_DEFAULT_POLICY && requires {
                    sample.position_monotonic(current_t, planar_arc_interval);
                  }) {
      if (balanced && reuse_step) {
        HS_PLOT_STALL_START(position_start);
        smp.pos = sample.position_monotonic(current_t, planar_arc_interval);
        HS_PLOT_RENDER_COUNT(adaptive_samples);
        HS_PLOT_STALL_STOP(adaptive_sim, position_start);
#if HS_ENABLE_TEST_HOOKS
        ++g_planar_position_samples;
#endif
        reuse_step = false;
      } else {
        smp = adaptive_sample(current_t);
        default_desired_step = adaptive_step(smp);
        if (balanced) {
          reuse_step =
              world_identity &&
              can_reuse_step(smp, default_desired_step, previous_full_step,
                             previous_full_tangent, base_step);
          previous_full_step = default_desired_step;
          previous_full_tangent = smp.tan;
        }
      }
    } else {
      smp = adaptive_sample(current_t);
      default_desired_step = adaptive_step(smp);
    }
    desired_step = default_desired_step;
    if constexpr (NON_DEFAULT_POLICY) {
      if (balanced)
        desired_step = balanced_step(default_desired_step, base_step);
    }
    desired_step *= backstop_stretch;
  }

  /**
   * @brief Shades and plots the segment's final endpoint.
   * @param pipeline Pipeline that plots the endpoint.
   * @param canvas Target canvas.
   * @param fragment_shader Fragment shader.
   * @param arc_uv Planar v0/v1 stamp.
   * @param next Segment end.
   */
  template <typename PipelineT, typename FragmentShaderT, typename StampT>
  HS_HOT_INLINE void plot_terminal(PipelineT &pipeline, Canvas &canvas,
                                   FragmentShaderT &fragment_shader,
                                   const StampT &arc_uv,
                                   const Fragment &next) const {
    std::optional<float> alpha_scale;
    if constexpr (NON_DEFAULT_POLICY) {
      // Gain the endpoint by the arc it actually stands in for, floored
      // at the default step so it never dims below the DEFAULT policy.
      if (balanced)
        alpha_scale = endpoint_alpha_scale(endpoint_gap, default_desired_step,
                                           desired_step);
    }
    plot_vertex<INTERPOLATE_REGISTERS>(pipeline, canvas, fragment_shader,
                                       arc_uv, next, total_dist, alpha_scale);
  }
};

/**
 * @brief True when edge @p i spans at most one screen step.
 * @tparam W,H Rasterization resolution.
 * @param edge_flags Per-edge visibility bytes, or null.
 * @param i Edge index.
 * @param a Edge start.
 * @param b Edge end.
 * @details A classified edge reads EDGE_ONE_DOT; any other edge evaluates
 * edge_fits_one_dot, which may return a false negative.
 * @return Whether the edge plots as a single dot.
 */
template <int W, int H>
HS_HOT_INLINE inline bool edge_spans_one_dot(const uint8_t *edge_flags,
                                             size_t i, const math::Vector &a,
                                             const math::Vector &b) {
  return edge_flags != nullptr &&
                 has_edge_flag(edge_flags, i, RasterOptions::EDGE_CLASSIFIED)
             ? has_edge_flag(edge_flags, i, RasterOptions::EDGE_ONE_DOT)
             : edge_fits_one_dot<W, H>(a, b);
}

/** @brief Selects edge visibility and retains reusable planar cull samples.
 * @tparam W,H Rasterization dimensions.
 * @tparam ReusePlanarSamples Whether the caller can reuse planar cull work.
 * @tparam PipelineT,Columns Pipeline and clip-column types.
 * @param pipeline Prepared render pipeline.
 * @param cr,xc Clip region and its prepared columns.
 * @param start,end Segment endpoints.
 * @param planar_basis Active planar chart, or null for a geodesic edge.
 * @param edge_flags Optional precomputed edge visibility.
 * @param i Segment index.
 * @param opts Raster options including the sampler rebuild oracle.
 * @param planar_cull_span,planar_cull_end,reuse_planar_cull_samples Retained cull outputs.
 * @return Whether the rendered edge can touch the active clip. */
template <int W, int H, bool ReusePlanarSamples, typename PipelineT,
          typename Columns>
HS_HOT_INLINE inline bool select_edge_visibility(
    PipelineT &pipeline, const ClipRegion &cr, const Columns &xc,
    const math::Vector &start, const math::Vector &end,
    const math::Basis *planar_basis, const uint8_t *edge_flags, size_t i,
    [[maybe_unused]] const RasterOptions &opts,
    PlanarEdgeSpan &planar_cull_span, math::Vector &planar_cull_end,
    bool &reuse_planar_cull_samples) {
  bool visible;
  if constexpr (ReusePlanarSamples) {
    bool rebuild_planar_sampler = false;
#if HS_ENABLE_TEST_ORACLES
    rebuild_planar_sampler = opts.rebuild_planar_sampler;
#endif
    if (edge_flags != nullptr) {
      visible = has_edge_flag(edge_flags, i, RasterOptions::EDGE_VISIBLE);
    } else if (planar_basis && xc.active && !rebuild_planar_sampler) {
      planar_cull_span = make_planar_edge_span(start, end, *planar_basis);
      visible =
          planar_edge_visible_in_clip<W, H>(cr, xc, start, end, *planar_basis,
                                            planar_cull_span, &planar_cull_end);
      reuse_planar_cull_samples = visible;
    } else {
      visible = edge_visible_in_clip<W, H>(pipeline, cr, xc, start, end,
                                           planar_basis);
    }
  } else {
    visible = edge_flags != nullptr
                  ? has_edge_flag(edge_flags, i, RasterOptions::EDGE_VISIBLE)
                  : edge_visible_in_clip<W, H>(pipeline, cr, xc, start, end,
                                               planar_basis);
  }
  return visible;
}

/**
 * @brief Adaptively rasterize a fragment polyline onto the sphere.
 *
 * Walks consecutive fragment pairs, picks a geodesic or planar interpolation
 * strategy per segment, sub-steps each segment at ≈one-pixel SCREEN-space
 * density (screen_step, clamped near the poles), and plots through the pipeline.
 * Segments whose row/column reach lies outside the active clip region are
 * culled.
 *
 * @tparam W,H Rasterization resolution (pixel grid).
 * @tparam Cfg Compile-time behavior selection; see RasterConfig.
 * @tparam PipelineT Pipeline type.
 * @tparam FragmentShaderT Fragment shader type for direct raster pipelines.
 * @param pipeline Render pipeline that plots fragments.
 * @param canvas Target canvas (supplies the active clip band).
 * @param points Fragment polyline to rasterize.
 * @param fragment_shader Per-fragment shader applied before plotting; must be
 *                        non-null. An empty FragmentShaderRef traps once per
 *                        polyline; a typed shader cannot be empty.
 * @param opts Optional loop/projection/culling behaviors.
 */
template <int W, int H, RasterConfig Cfg = {}, typename PipelineT = PipelineRef,
          typename FragmentShaderT = FragmentShaderRef>
  requires(!Cfg.timed)
static void rasterize(PipelineT &pipeline, Canvas &canvas,
                      const Fragments &points, FragmentShaderT fragment_shader,
                      RasterOptions opts = {}) {
  constexpr bool SINGLE_PASS = Cfg.single_pass;
  constexpr bool OPEN_GEODESIC = Cfg.open_geodesic;
  constexpr bool ALLOW_OMIT_END = Cfg.allow_omit_end;
  constexpr bool DERIVE_PLANAR_ARC_REGISTERS = Cfg.derive_planar_arc_registers;
  constexpr bool INTERPOLATE_REGISTERS = Cfg.interpolate_registers;
  constexpr RasterSamplingPolicy SAMPLING_POLICY = Cfg.sampling_policy;
  constexpr bool REPLAY_POLICY =
      !SINGLE_PASS && SAMPLING_POLICY != RasterSamplingPolicy::DEFAULT;
  if constexpr (OPEN_GEODESIC)
    HS_CHECK(!opts.loop.is_closed() && opts.projection.basis() == nullptr &&
                 (ALLOW_OMIT_END || !opts.omit_end) &&
                 opts.loop.seam() == nullptr,
             "open_geodesic rasterize takes no loop, planar or omit-end "
             "options");
  if constexpr (SAMPLING_POLICY == RasterSamplingPolicy::DEFAULT)
    HS_CHECK(!opts.balanced_sampling,
             "balanced_sampling requires a non-default sampling policy");
  // A canvas that is not W x H plots through a pipeline whose wrap period and
  // framebuffer stride disagree.
  HS_CHECK(canvas.width() == W && canvas.height() == H,
           "canvas size differs from the plot's W/H");
  // A direct-raster sink writes through a cached framebuffer base; the canvas
  // double-buffers, so a stale base is the buffer the display is scanning out.
  if constexpr (requires { pipeline.prepared_for(canvas); })
    HS_CHECK(pipeline.prepared_for(canvas),
             "plot raster pipeline not prepared for this canvas");
  // Erasure collapses pipeline and shader; the erased call matches neither
  // clause so recursion ends.
  if constexpr (!pipeline_direct_raster_path<PipelineT>() &&
                (!std::same_as<std::decay_t<PipelineT>, PipelineRef> ||
                 !std::same_as<std::decay_t<FragmentShaderT>,
                               FragmentShaderRef>)) {
    PipelineRef erased(pipeline);
    FragmentShaderRef erased_shader(fragment_shader);
    rasterize<W, H, Cfg>(erased, canvas, points, erased_shader, opts);
    return;
  }
  const bool world_identity = [&] {
    if constexpr (requires { pipeline.world_transform_is_identity; })
      return pipeline.world_transform_is_identity;
    else
      return true;
  }();
  HS_PLOT_COUNT(rings);
  const bool close_loop = OPEN_GEODESIC ? false : opts.loop.is_closed();
  const math::Basis *planar_basis =
      OPEN_GEODESIC ? nullptr : opts.projection.basis();
  const bool omit_end =
      (OPEN_GEODESIC && !ALLOW_OMIT_END) ? false : opts.omit_end;
  const uint8_t *edge_flags = opts.projection.flags().data();
  const float *point_rows = opts.point_projections.rows();
  const float *point_cols = opts.point_projections.cols();
  const Fragment *loop_seam = OPEN_GEODESIC ? nullptr : opts.loop.seam();
  [[maybe_unused]] const bool balanced_sampling =
      SAMPLING_POLICY == RasterSamplingPolicy::BALANCED ||
      (SAMPLING_POLICY == RasterSamplingPolicy::SELECTABLE &&
       opts.balanced_sampling);
  const ScreenStepAxes step_axes =
      world_identity ? ScreenStepAxes{} : screen_step_axes(pipeline);
  size_t len = points.size();
  const auto check_point = [](const Fragment &point) {
    HS_CHECK(std::isfinite(point.pos.x) && std::isfinite(point.pos.y) &&
                 std::isfinite(point.pos.z),
             "rasterize control points must be finite");
  };
  for (const Fragment &point : points)
    check_point(point);
  if (loop_seam)
    check_point(*loop_seam);
  // Trap an empty shader once per polyline, even when every edge culls.
  if constexpr (std::same_as<std::decay_t<FragmentShaderT>, FragmentShaderRef>)
    HS_CHECK(fragment_shader, "rasterize requires a non-null fragment_shader");
  // A degenerate path is not drawn; a dot needs the vertex duplicated.
  if (len < 2)
    return;
  HS_CHECK(point_rows == nullptr || opts.point_projections.size() == len,
           "hoisted point projections need one entry per polyline point");

  size_t count = close_loop ? len : len - 1;
  HS_CHECK(edge_flags == nullptr || opts.projection.flags().size() == count,
           "edge_flags length must match the rasterized edge count");
  const PlotWindow window(opts.plot_t_start, opts.plot_t_end);
  HS_CHECK(!window.is_active() || count == 1,
           "a plot window requires a single-segment polyline");
  HS_PLOT_ADD(edges, count);
  // scratch_arena_a is a LIFO bump allocator; a raw pointer into it must not
  // outlive the scope that produced it.
  ScratchScope sc_guard(scratch_arena_a);
  ArenaVector<float> steps_cache;
  // Cache one segment's adaptive steps; the simulation capacity is a backstop.
  // Single-pass emission uses the same bound without binding cache storage.
  size_t max_cache = rasterize_step_budget<W>();
#if HS_ENABLE_TEST_ORACLES
  if (g_step_budget_override != 0 && g_step_budget_override < max_cache)
    max_cache = g_step_budget_override;
#endif
  if constexpr (!SINGLE_PASS)
    steps_cache.bind(scratch_arena_a, max_cache);
  [[maybe_unused]] std::conditional_t<REPLAY_POLICY, ArenaVector<float>,
                                      std::nullptr_t> default_steps{};
  if constexpr (REPLAY_POLICY)
    default_steps.bind(scratch_arena_a, max_cache);

  const bool has_planar_basis = (planar_basis != nullptr);
  constexpr bool REUSE_PLANAR_CULL_SAMPLES =
      SINGLE_PASS && !DERIVE_PLANAR_ARC_REGISTERS && !INTERPOLATE_REGISTERS &&
      pipeline_hoistable_cull<PipelineT>();
  auto segment_next = [&](size_t i) -> const Fragment & {
    if (loop_seam != nullptr && i + 1 == len)
      return *loop_seam;
    return points[(i + 1) % len];
  };
  PlanarArcTable<DERIVE_PLANAR_ARC_REGISTERS> arcs;
  PlanarArcStamp<DERIVE_PLANAR_ARC_REGISTERS> arc_uv =
      arcs.bind_and_measure(points, segment_next, count, planar_basis);

  // Adaptively sub-step and plot one segment. `sample(t)` returns the sphere
  // point and tangent estimate at arc fraction t in [0,1] under the chosen
  // strategy, `sample.pos(t)` the point alone; `total_dist` is the segment's
  // on-sphere length estimate (radians). Endpoints are omitted on interior /
  // closed segments so a shared vertex isn't plotted twice.
  auto process_segment = [&](auto &&sample, const Fragment &curr,
                             const Fragment &next, float total_dist,
                             bool is_last_segment) HS_HOT_INLINE {
    // Coincident endpoints emit at most one dot.
    if (total_dist < math::EPS_GEOMETRIC) {
      bool should_omit = close_loop || !is_last_segment || omit_end;
      if (!should_omit && window.plots_start())
        plot_vertex<INTERPOLATE_REGISTERS>(pipeline, canvas, fragment_shader,
                                           arc_uv, curr, 0.0f);
      return;
    }

    // Equatorial step 2π/W: screen_step cap and balanced-threshold reference.
    constexpr float BASE_STEP = math::RADIANS_PER_COLUMN<W>;
    auto adaptive_step = [&](const SamplePT &value) {
      if (!world_identity && step_axes.usable())
        return screen_step_from_axes<W, H>(value, step_axes);
      if constexpr (std::same_as<std::decay_t<PipelineT>, PipelineRef>) {
        return pipeline_screen_step<W, H>(pipeline, value, world_identity,
                                          &step_axes);
      } else {
        if (!world_identity)
          return pipeline_screen_step<W, H>(pipeline, value, false, &step_axes);
        return screen_step<W, H>(value.pos, value.tan, BASE_STEP);
      }
    };
    int planar_arc_interval = 0;
    auto adaptive_sample = [&](float t) -> SamplePT {
      HS_PLOT_STALL_START(adaptive_start);
      SamplePT result;
      if constexpr (SINGLE_PASS && !DERIVE_PLANAR_ARC_REGISTERS &&
                    !INTERPOLATE_REGISTERS && requires {
                      sample.one_pass_monotonic(t, planar_arc_interval);
                    }) {
        result = sample.one_pass_monotonic(t, planar_arc_interval);
#if HS_ENABLE_TEST_HOOKS
        ++g_planar_full_samples;
#endif
      } else if constexpr (SINGLE_PASS && requires { sample.one_pass(t); })
        result = sample.one_pass(t);
      else
        result = sample(t);
      HS_PLOT_RENDER_COUNT(adaptive_samples);
      HS_PLOT_STALL_STOP(adaptive_sim, adaptive_start);
      return result;
    };
    HS_PLOT_COUNT(sim_samples);
    SamplePT smp = adaptive_sample(0.0f);
    float first_step = adaptive_step(smp);

    // FAST PATH: the whole segment spans ≤ one screen step, so a single dot
    // covers it. Keyed on screen length: a base_step arc can still cross
    // several pixels on a steep/near-polar segment.
    if (total_dist <= first_step) {
      HS_PLOT_COUNT(one_dot);
      if (window.plots_start())
        plot_vertex<INTERPOLATE_REGISTERS>(pipeline, canvas, fragment_shader,
                                           arc_uv, curr, 0.0f);
      if (!close_loop && is_last_segment && !omit_end && window.plots_end())
        plot_vertex<INTERPOLATE_REGISTERS>(pipeline, canvas, fragment_shader,
                                           arc_uv, next, total_dist);
      return;
    }

    // Size each sub-step so consecutive samples land ~SCREEN_STEP_PX apart in
    // screen space. `smp`/`first_step` seed the first iteration.
    if constexpr (SINGLE_PASS) {
      HS_PROFILE_DEEP(plot_seg_single_pass);
      SinglePassWalk<Cfg> walk(smp, first_step, total_dist, BASE_STEP,
                               balanced_sampling);
      while (walk.unfinished()) {
        math::Vector p;
        walk.unit_position(p, sample);
        if (window.contains(walk.current_t))
          walk.plot_sample(pipeline, canvas, fragment_shader, arc_uv, curr,
                           next, p);
        if (walk.note_backstop(max_cache))
          break;
        HS_PLOT_MAX(steps_peak, walk.step_count);
        if (walk.advance())
          walk.resample(sample, planar_arc_interval, adaptive_sample,
                        adaptive_step, world_identity);
      }
      if (!close_loop && is_last_segment && !omit_end && window.plots_end())
        walk.plot_terminal(pipeline, canvas, fragment_shader, arc_uv, next);
      return;
    }

    // Walks the segment at the adaptive step, caching each step; returns the
    // simulated arc.
    auto simulate_steps = [&]() HS_HOT_INLINE -> float {
      HS_PROFILE_DEEP(plot_seg_sim);
      float sim_dist = 0.0f;
      while (sim_dist < total_dist) {
        float step = steps_cache.is_empty() ? first_step : adaptive_step(smp);

        // Backstop on cache overflow: the normalized replay stretches the
        // cached steps over the rest of the segment.
        if (steps_cache.size() >= steps_cache.capacity()) {
          HS_PLOT_COUNT(backstops);
          HS_SCAN_METRIC(hs::g_scan_metrics.plot_backstop_hits++);
          break;
        }
        if constexpr (REPLAY_POLICY) {
          default_steps.push_back(step);
          if (balanced_sampling)
            step = balanced_step(step, BASE_STEP);
        }
        steps_cache.push_back(step);
        HS_PLOT_MAX(steps_peak, steps_cache.size());
        sim_dist += step;

        if (sim_dist < total_dist) {
          HS_PLOT_COUNT(sim_samples);
          smp = adaptive_sample(sim_dist / total_dist);
        }
      }
      return sim_dist;
    };

    // Balanced alpha gain of the sample that takes cached step j.
    [[maybe_unused]] auto step_alpha =
        [&](auto j) HS_HOT_INLINE -> std::optional<float> {
      if (!balanced_sampling)
        return std::nullopt;
      return steps_cache[j] / default_steps[j];
    };

    // Plots the cached steps, each scaled by `scale`; `omit_last` drops the
    // final endpoint.
    auto replay_steps = [&](float scale, bool omit_last) HS_HOT_INLINE {
      // Normalize interpolated positions before vector_to_pixel's acos(v.y).
      HS_PROFILE_DEEP(plot_seg_draw);
      if (window.plots_start()) {
        HS_PLOT_STALL_START(replay_start);
        HS_PLOT_COUNT(replay_samples);
        HS_PLOT_COUNT(normalizations);
        math::Vector start_pos = newton_unit(sample.pos(0.0f));
        Fragment f;
        lerp_fragment<INTERPOLATE_REGISTERS>(f, curr, next, 0.0f, start_pos);
        arc_uv.stamp(f, 0.0f);
        HS_PLOT_STALL_STOP(normalized_replay, replay_start);
        if constexpr (REPLAY_POLICY)
          shade_and_plot(pipeline, canvas, fragment_shader, start_pos, f,
                         step_alpha(0));
        else
          shade_and_plot(pipeline, canvas, fragment_shader, start_pos, f);
      }

      size_t loop_limit =
          omit_last ? steps_cache.size() - 1 : steps_cache.size();
      float current_dist = 0.0f;

      for (size_t j = 0; j < loop_limit; j++) {
        float step = steps_cache[j] * scale;
        current_dist += step;

        const bool terminal = !omit_last && j == loop_limit - 1;
        float t = replay_t(terminal, current_dist, total_dist);

        if (window.excludes(t))
          continue;

        // `t` follows the rendered arc length. Under a planar basis
        // `PlanarArcStamp::stamp` rewrites the lerped v0/v1 from the sampled
        // arc, so arc-keyed shaders track the drawn position.
        HS_PLOT_STALL_START(replay_start);
        HS_PLOT_COUNT(replay_samples);
        HS_PLOT_COUNT(normalizations);
        math::Vector p = terminal ? next.pos : newton_unit(sample.pos(t));
        Fragment f;
        lerp_fragment<INTERPOLATE_REGISTERS>(f, curr, next, t, p);
        arc_uv.stamp(f, current_dist);
        HS_PLOT_STALL_STOP(normalized_replay, replay_start);
        if constexpr (REPLAY_POLICY) {
          std::optional<float> alpha_scale;
          if (!terminal)
            alpha_scale = step_alpha(j + 1);
          else if (balanced_sampling)
            alpha_scale =
                endpoint_alpha_scale(step, default_steps[j], steps_cache[j]);
          shade_and_plot(pipeline, canvas, fragment_shader, p, f, alpha_scale);
        } else {
          shade_and_plot(pipeline, canvas, fragment_shader, p, f);
        }
      }
    };

    steps_cache.clear();
    if constexpr (REPLAY_POLICY)
      default_steps.clear();
    const float sim_dist = simulate_steps();
    // scale <= 1 normally (the final step overshoots); > 1 after a backstop
    // break. Either way the replay spans exactly total_dist.
    HS_CHECK(sim_dist > 0.0f,
             "rasterize: simulated segment length is not positive");
    replay_steps(total_dist / sim_dist,
                 close_loop || !is_last_segment || omit_end);
  };

  const auto &cr = canvas.clip();
  const bool clip_active = !cr.is_full();
  const auto xc = cr.x_clip();

  // Emits one shader-run dot for points[k]; the precomputed projection is
  // consumed only when no world stage would lift it back to a world vector.
  auto plot_dot = [&](const Fragment &src, size_t k) {
    if (window.skips_vertex(k))
      return;
    Fragment f;
    seed_fragment<INTERPOLATE_REGISTERS>(f, src);
    shade_fragment(fragment_shader, src.pos, f);
    if constexpr (pipeline_hoistable_projection<PipelineT>()) {
      if (point_rows != nullptr && point_cols != nullptr) {
        HS_PLOT_COUNT(plotted_samples);
        pipeline.plot(canvas, point_cols[k], point_rows[k], f.color.color,
                      f.age, f.color.alpha);
        return;
      }
    }
    HS_PLOT_COUNT(plotted_samples);
    pipeline.plot(canvas, src.pos, f.color.color, f.age, f.color.alpha);
  };

  for (size_t i = 0; i < count; i++) {
    const Fragment &curr = points[i];
    const Fragment &next = segment_next(i);
    bool is_last_segment = (i == count - 1);
    PlanarEdgeSpan planar_cull_span;
    math::Vector planar_cull_end;
    bool reuse_planar_cull_samples = false;

    // --- Interpolation Strategy Selection ---
    // Branch-cut guard: the planar projection is singular at the basis antipode,
    // so a segment with an endpoint there falls back to a geodesic edge.
    bool antipodal_seam = false;
    if (has_planar_basis)
      antipodal_seam = arcs.is_active()
                           ? arcs.seam(i)
                           : at_planar_antipode(curr.pos, *planar_basis) ||
                                 at_planar_antipode(next.pos, *planar_basis);
    const bool use_planar = planar_basis && !antipodal_seam;

    arcs.advance(i, arc_uv);

    // Segment culling — skip if the edge's rendered row/column reach
    // (arc bulge included) lies outside the clip band; precomputed bits replace
    // the evaluation when the producer already ran the same predicate.
    if (clip_active) {
      HS_PLOT_COUNT(cull_tests);
      HS_PROFILE_DEEP(plot_seg_cull);
      const bool visible =
          select_edge_visibility<W, H, REUSE_PLANAR_CULL_SAMPLES>(
              pipeline, cr, xc, curr.pos, next.pos,
              use_planar ? planar_basis : nullptr, edge_flags, i, opts,
              planar_cull_span, planar_cull_end, reuse_planar_cull_samples);
      if (!visible) {
        HS_PLOT_COUNT(culled);
        continue;
      }
    }

    // Single-dot shortcut: an edge proven to span <= one screen step renders
    // exactly as process_segment's fast path (`PlanarArcStamp::stamp` is a
    // no-op without a planar basis), so plot it without building the sampler.
    // A predicate false negative falls through and re-evaluates exactly.
    const bool one_dot =
        world_identity && !has_planar_basis &&
        edge_spans_one_dot<W, H>(edge_flags, i, curr.pos, next.pos);
    if (one_dot) {
      HS_PLOT_COUNT(one_dot);
      plot_dot(curr, i);
      if (!close_loop && is_last_segment && !omit_end)
        plot_dot(next, i + 1);
      continue;
    }

    if (use_planar) {
      HS_PLOT_COUNT(planar);
      if constexpr (REUSE_PLANAR_CULL_SAMPLES) {
        PlanarEdgeSampler sampler;
        if (reuse_planar_cull_samples) {
          sampler = make_planar_edge_sampler(planar_cull_span, planar_cull_end,
                                             *planar_basis);
        } else {
          sampler = make_planar_edge_sampler(curr.pos, next.pos, *planar_basis);
        }
        process_segment(sampler, curr, next, sampler.dist, is_last_segment);
      } else {
        rasterize_planar_strategy(curr, next, *planar_basis, is_last_segment,
                                  process_segment);
      }
    } else {
      HS_PLOT_COUNT(geodesic);
      rasterize_geodesic_strategy(curr, next, is_last_segment, process_segment);
    }
  }
}

HS_O3_END

} // namespace Plot
