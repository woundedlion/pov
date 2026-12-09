/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/math/scalar_kernels.h"
#include <algorithm>
#include <optional>
#include <type_traits>
#include "core/render/sdf.h"
#include "core/render/shading.h"
#include "core/render/render_policy.h"
#include "core/color/color.h"
#include "core/render/filter/pipeline.h"
#include "core/containers/static_circular_buffer.h"
#include "core/render/canvas.h"
#include "core/platform/platform.h"
#include "core/render/scan/column_basis.h"
#include "core/render/scan/pullback_chain.h"
#include "core/render/spacetime.h"
#include "core/render/scan/raster_support.h"

/**
 * @file raster.h
 * @brief The shared scanline kernel: pole LOD, the per-pixel body, interval and
 * row-span assembly, scan_region and the rasterize/rasterize_solid entry points.
 */
/**
 * @brief The Scan namespace contains area-filling scanline drawing primitives.
 * @details Template entry points deduce the concrete sink type. Explicit
 * ScanRef or PipelineRef parameters erase the sink. Column-time scans use
 * ScanRef when erasing the sink.
 */
namespace Scan {

/**
 * @brief Erased shader of a column-time scan: a plain shader, or one that
 *        reads its column's sweep time.
 * @details Both forms share one column-time instantiation per shape. A plain
 * shader runs once per settled pole-LOD block; a time-aware one runs once per
 * column at that column's sweep fraction.
 */
struct ColumnShader {
  FragmentShaderRef plain; ///< Shader run when `timed` is unset.
  TimedShaderRef timed;    ///< Shader taking its column's sweep fraction.
  bool reads_time = false; ///< Whether `timed` is the shader.

  /**
   * @brief Wraps a plain shader.
   * @param shader Shader invoked per covered pixel.
   */
  ColumnShader(FragmentShaderRef shader) : plain(shader) {}

  /**
   * @brief Wraps a shader that reads its column's sweep time.
   * @param shader Shader invoked per covered column.
   */
  ColumnShader(TimedShaderRef shader) : timed(shader), reads_time(true) {}

  /**
   * @brief Runs the plain shader.
   * @param p Shaded direction.
   * @param frag Fragment to shade.
   */
  HS_HOT_INLINE void operator()(const math::Vector &p, Fragment &frag) const {
    plain(p, frag);
  }

  /**
   * @brief Runs the time-aware shader.
   * @param p Shaded direction.
   * @param frag Fragment to shade.
   * @param time Column's sweep fraction.
   */
  HS_HOT_INLINE void operator()(const math::Vector &p, Fragment &frag,
                                float time) const {
    timed(p, frag, time);
  }
};

/**
 * @brief Whether a column-time shader runs once per column.
 * @tparam TIMED Whether the shader reads its column's sweep time.
 * @tparam S Fragment shader type.
 * @param shader The draw's fragment shader.
 * @return TIMED, refined by the shader's moves() when it has one.
 */
template <bool TIMED, typename S>
HS_HOT_INLINE inline bool shades_per_column([[maybe_unused]] S &shader) {
  if constexpr (TIMED) {
    if constexpr (requires { shader.moves(); })
      return shader.moves();
  }
  return TIMED;
}

/**
 * @brief Anti-aliased coverage of a solid shape at a signed distance.
 * @param d Signed distance to the surface, negative inside.
 * @param pixel_width Angular width of one column, the AA half-reach.
 * @return Coverage in [0, 1]; 1 at or inside a full pixel of depth.
 * @details Shared edges of separately composited solids use source-over: two
 * half-covered faces produce 0.75 coverage, not a fully covered union.
 */
__attribute__((always_inline)) inline float solid_coverage(float d,
                                                           float pixel_width) {
  if (d <= -pixel_width)
    return 1.0f;
  return math::quintic_kernel(0.5f - d / (2.0f * pixel_width));
}

/**
 * @brief Admits a solid sample for shading and resolves its coverage.
 * @tparam W Canvas width in pixels; one column is the AA half-reach.
 * @param d Signed distance to the surface, negative inside.
 * @param alpha Receives the coverage when @p d is inside the AA reach.
 * @return Whether the sample is inside the AA reach with coverage above
 *         MIN_ALPHA.
 * @details Counts each sample inside the AA reach as a shade candidate.
 */
template <int W> HS_HOT_INLINE inline bool solid_admit(float d, float &alpha) {
  constexpr float PIXEL_WIDTH = 2.0f * math::PI_F / W;
  if (d >= PIXEL_WIDTH)
    return false;
  HS_SCAN_METRIC(hs::g_scan_metrics.shade_candidates++);
  HS_PROBE_COUNT(n_alpha);
  HS_PROBE_MARK(hs_ta);
  alpha = solid_coverage(d, PIXEL_WIDTH);
  HS_PROBE_SPAN(alpha, hs_ta);
  return alpha > MIN_ALPHA;
}

/**
 * @brief Bounding-box debug tint of a shaded color.
 * @param color Shaded color.
 * @return @p color halfway to white.
 */
HS_HOT_INLINE inline Pixel debug_tint(const Pixel &color) {
  return color.lerp16(Pixel(65535, 65535, 65535), 65535 / 2);
}

/**
 * @brief Plots one color across consecutive columns of a row.
 * @tparam ADMITTED Whether the columns are admitted, so plot_admitted() may
 *         skip the sink's bounds checks.
 * @tparam PipelineT Plotting sink type.
 * @param pipeline Plotting sink.
 * @param canvas Destination canvas.
 * @param x First column.
 * @param span Column count.
 * @param y Row.
 * @param color Sample color.
 * @param age Sample age.
 * @param alpha Sample coverage.
 */
template <bool ADMITTED, typename PipelineT>
HS_HOT_INLINE inline void plot_span(PipelineT &pipeline, Canvas &canvas, int x,
                                    int span, int y, const Pixel &color,
                                    float age, float alpha) {
  for (int column = x; column < x + span; ++column) {
    if constexpr (ADMITTED)
      plot_admitted(pipeline, canvas, column, y, color, age, alpha);
    else
      pipeline.plot(canvas, column, y, color, age, alpha);
  }
}

/**
 * @brief Shades an admitted solid sample and plots it across a column span.
 * @tparam W Canvas width in pixels.
 * @tparam TIMED Whether @p shader has a time-aware form.
 * @tparam MINIMAL Whether only `v1` is loaded; see rasterize_face.
 * @tparam ADMITTED Whether the span's columns are admitted; see plot_span.
 * @tparam PipelineT Plotting sink type.
 * @tparam ShaderT Fragment shader type.
 * @param pipeline Plotting sink.
 * @param canvas Destination canvas.
 * @param x First column of the span.
 * @param time_x @p x or its arm twin, whichever the caller indexes cheaper;
 *        sweep times count from it.
 * @param span Columns the sample covers.
 * @param y Row.
 * @param p Shaded direction.
 * @param result Distance query of @p p.
 * @param frag Fragment scratch.
 * @param shader Fragment shader.
 * @param alpha Coverage from solid_admit().
 * @param per_column Whether the time-aware form shades each column at its
 *        sweep time; read only with TIMED.
 * @param debug Whether to tint the shaded color and plot at full coverage.
 * @details Each column shaded on its own receives freshly loaded inputs, so
 * a shader's writes to its input registers never reach another column.
 */
template <int W, bool TIMED, bool MINIMAL, bool ADMITTED, typename PipelineT,
          typename ShaderT>
HS_HOT_INLINE inline void
shade_solid_span(PipelineT &pipeline, Canvas &canvas, int x, int time_x,
                 int span, int y, const math::Vector &p,
                 const SDF::DistanceResult &result, Fragment &frag,
                 ShaderT &shader, float alpha, [[maybe_unused]] bool per_column,
                 bool debug = false) {
  const auto load = [&]() HS_HOT_INLINE {
    if constexpr (MINIMAL) {
#ifndef NDEBUG
      frag.poison_inputs();
#endif
      frag.v1 = result.raw_dist;
    } else {
      load_fragment(frag, result, p, 0.0f);
    }
  };
  const auto finish = [&]() HS_HOT_INLINE {
    if (debug) {
      frag.color.color = debug_tint(frag.color.color);
      frag.color.alpha = 1.0f;
      alpha = 1.0f;
    }
  };
  const int step = TIMED && per_column ? 1 : span;
  int column = x;
  do {
    load();
    if constexpr (TIMED) {
      if (per_column)
        shader(p, frag,
               Spacetime::SamplingSurface<W>::time(time_x + (column - x)));
      else
        shader(p, frag);
    } else {
      shader(p, frag);
    }
    finish();
    if (frag.color.alpha > MIN_ALPHA)
      plot_span<ADMITTED>(pipeline, canvas, column, step, y, frag.color.color,
                          frag.age, frag.color.alpha * alpha);
    column += step;
  } while (column < x + span);
}

/**
 * @brief Distance state captured for one generic raster call.
 * @details Row preparation records the widened clearance and block eligibility. Geometry and LUT
 * bindings remain fixed for the evaluator's lifetime.
 */
template <typename Shape> struct PreparedDistance : SDF::DirectDistance {
  static constexpr bool HAS_FACE = false; ///< Contains an untransformed Face.
  float threshold = 0.0f;     ///< Shading threshold plus block clearance.
  bool block_allowed = false; ///< Row supports block settlement.
  /** @brief Captures distance state from the shape. */
  explicit PreparedDistance(const Shape &) {}
  /**
   * @brief Prepares clearance and report bounds for one latitude.
   * @param shape Shape captured by this evaluator.
   * @param widened_threshold Shading threshold plus block clearance.
   */
  void prepare_row([[maybe_unused]] const Shape &shape, float widened_threshold,
                   float, float) {
    threshold = widened_threshold;
    block_allowed = threshold <= SDF::reject_margin<Shape>;
  }
};

/** @brief Cached Face probe flags, cull cosine, and latitude certificate. */
template <> struct PreparedDistance<SDF::PreparedFace> {
  static constexpr bool HAS_FACE = true; ///< Contains an untransformed Face.
  float min_cos;              ///< Cosine of the radial cull boundary.
  uint32_t flags;             ///< Face distance dispatch flags.
  float horizontal_radius;    ///< Center projection onto the equatorial plane.
  bool block_allowed = false; ///< Row supports block settlement.
  float threshold = 0.0f;     ///< Shading threshold plus block clearance.

  /**
   * @brief Captures distance state from the shape.
   * @param shape Face whose geometry and LUT bindings remain fixed.
   */
  explicit PreparedDistance(const SDF::PreparedFace &shape)
      : min_cos(1.0f / sqrtf(1.0f + shape.cull_radius_sq())),
        flags(shape.probe_flags()),
        horizontal_radius(sqrtf(shape.centroid().x * shape.centroid().x +
                                shape.centroid().z * shape.centroid().z)) {}

  /**
   * @brief Evaluates distance with captured leaf state.
   * @tparam ComputeUVs Whether to compute shader registers.
   * @param shape Shape captured by this evaluator.
   * @param p Unit query direction.
   * @param res Output distance and shader registers.
   */
  template <bool ComputeUVs>
  __attribute__((flatten)) HS_NOINLINE_NOCLONE void
  distance(const SDF::PreparedFace &shape, const math::Vector &p,
           SDF::DistanceResult &res) const {
    shape.template distance_with_flags<ComputeUVs>(p, res, FLT_MAX, flags,
                                                   min_cos);
  }
  /**
   * @brief Prepares clearance and report bounds for one latitude.
   * @param shape Shape captured by this evaluator.
   * @param widened_threshold Shading threshold plus block clearance.
   * @param sin_phi Sine of the row's polar angle.
   * @param cos_phi Cosine of the row's polar angle.
   */
  void prepare_row(const SDF::PreparedFace &shape, float widened_threshold,
                   float sin_phi, float cos_phi) {
    threshold = widened_threshold;
    const float latitude_cos = shape.centroid().y * cos_phi;
    // Enclose trig-table and dot-product rounding at the row's cosine extrema.
    const float extent =
        horizontal_radius * fabsf(sin_phi) + 8.0f * FLT_EPSILON;
    const bool uniform =
        latitude_cos - extent >= min_cos || latitude_cos + extent < min_cos;
    // A uniform row has no sentinel boundary, including beyond the static band.
    block_allowed =
        uniform || threshold <= SDF::reject_margin<SDF::PreparedFace>;
  }
};

/** @brief Binds a face handle's geometry once for a generic scan. */
template <>
struct PreparedDistance<SDF::Face> : PreparedDistance<SDF::PreparedFace> {
  const SDF::PreparedFace *geometry; ///< Checked geometry for this scan.
  /** @brief Captures the handle's current geometry.
   * @param face Generation-checked face handle. */
  explicit PreparedDistance(const SDF::Face &face)
      : PreparedDistance<SDF::PreparedFace>(face.prepared()),
        geometry(&face.prepared()) {}
  /** @brief Evaluates the bound geometry.
   * @tparam ComputeUVs Whether shader registers are requested.
   * @param face Face captured by this probe.
   * @param p Unit query direction.
   * @param res Output distance and registers. */
  template <bool ComputeUVs>
  void distance([[maybe_unused]] const SDF::Face &face, const math::Vector &p,
                SDF::DistanceResult &res) const {
    PreparedDistance<SDF::PreparedFace>::template distance<ComputeUVs>(
        *geometry, p, res);
  }
  /** @brief Prepares one latitude's distance certificate.
   * @param face Captured face handle.
   * @param threshold Required clearance.
   * @param sp,cp Latitude sine and cosine. */
  void prepare_row([[maybe_unused]] const SDF::Face &face, float threshold,
                   float sp, float cp) {
    PreparedDistance<SDF::PreparedFace>::prepare_row(*geometry, threshold, sp,
                                                     cp);
  }
};

/** @brief Prepared child probes for hard CSG combinations. */
template <template <typename, typename> class Csg, typename A, typename B>
  requires(std::is_same_v<Csg<A, B>, SDF::Union<A, B>> ||
           std::is_same_v<Csg<A, B>, SDF::Intersection<A, B>> ||
           std::is_same_v<Csg<A, B>, SDF::Subtract<A, B>>)
struct PreparedDistance<Csg<A, B>> {
  /** @brief Whether either child contains an untransformed Face. */
  static constexpr bool HAS_FACE =
      PreparedDistance<std::remove_cvref_t<A>>::HAS_FACE ||
      PreparedDistance<std::remove_cvref_t<B>>::HAS_FACE;
  PreparedDistance<std::remove_cvref_t<A>> a; ///< First child evaluator.
  PreparedDistance<std::remove_cvref_t<B>> b; ///< Second child evaluator.
  float threshold = 0.0f;     ///< Shading threshold plus block clearance.
  bool block_allowed = false; ///< Row supports block settlement.

  /**
   * @brief Captures distance state from the shape.
   * @param shape Combination whose child geometry remains fixed.
   */
  explicit PreparedDistance(const Csg<A, B> &shape) : a(shape.a), b(shape.b) {}

  /**
   * @brief Evaluates distance with captured leaf state.
   * @tparam ComputeUVs Whether to compute shader registers.
   * @param shape Shape captured by this evaluator.
   * @param p Unit query direction.
   * @param res Output distance and shader registers.
   */
  template <bool ComputeUVs>
  void distance(const Csg<A, B> &shape, const math::Vector &p,
                SDF::DistanceResult &res) const {
    shape.template distance_with_probes<ComputeUVs>(p, res, a, b);
  }
  /**
   * @brief Evaluates a solid CSG probe outside the pixel body.
   * @param shape Combination captured by this evaluator.
   * @param p Unit query direction.
   * @param res Output distance result.
   */
  HS_NOINLINE_NOCLONE void distance_for_solid(const Csg<A, B> &shape,
                                              const math::Vector &p,
                                              SDF::DistanceResult &res) const {
    shape.template distance_with_probes<false>(p, res, a, b);
  }
  /**
   * @brief Prepares clearance and report bounds for one latitude.
   * @param shape Shape captured by this evaluator.
   * @param widened_threshold Shading threshold plus block clearance.
   * @param sin_phi Sine of the row's polar angle.
   * @param cos_phi Cosine of the row's polar angle.
   */
  void prepare_row(const Csg<A, B> &shape, float widened_threshold,
                   float sin_phi, float cos_phi) {
    threshold = widened_threshold;
    a.prepare_row(shape.a, threshold, sin_phi, cos_phi);
    b.prepare_row(shape.b, threshold, sin_phi, cos_phi);
    block_allowed = a.block_allowed && b.block_allowed;
  }
};

/**
 * @brief Captures Face state only for trees containing an untransformed Face.
 * @param shape Shape whose geometry remains fixed during the raster call.
 * @return Prepared leaf state, or a stateless distance forwarder; always the
 *         forwarder for a shape of mixed solidity.
 */
template <typename Shape> auto prepare_distance(const Shape &shape) {
  if constexpr (SDF::mixed_solidity<Shape>)
    return SDF::DirectDistance{};
  else if constexpr (PreparedDistance<Shape>::HAS_FACE)
    return PreparedDistance<Shape>(shape);
  else
    return SDF::DirectDistance{};
}

/**
 * @brief Prepares a distance probe's clearance for a pole-LOD row.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam Probe Prepared distance evaluator.
 * @tparam ShapeT Shape evaluated by the probe.
 * @param probe Evaluator receiving the row certificate.
 * @param shape Shape whose geometry bounds the row.
 * @param y Latitude row index.
 * @param debug Whether the scan renders debugging bounds.
 */
template <int W, int H, typename Probe, typename ShapeT>
__attribute__((always_inline)) inline void
prepare_probe_row(Probe &probe, const ShapeT &shape, int y, bool debug) {
  if constexpr (pole_lod_blocks<ShapeT> &&
                !std::is_same_v<Probe, SDF::DirectDistance>) {
    const int run = pole_lod_run(math::TrigLUT<W, H>::sin_phi[y]);
    if (run > 1 && !debug) {
      const float block_slack =
          pole_lod_block_slack<W>(run, math::TrigLUT<W, H>::cos_phi[y], shape);
      constexpr float THRESHOLD =
          ShapeT::is_solid ? 2.0f * math::PI_F / W : 0.0f;
      probe.prepare_row(shape, THRESHOLD + block_slack,
                        math::TrigLUT<W, H>::sin_phi[y],
                        math::TrigLUT<W, H>::cos_phi[y]);
    }
  }
}

/**
 * @brief Coverage process_pixel draws for a report of either solidity.
 * @tparam W Canvas width in pixels; one column is the solid AA half-reach.
 */
template <int W> struct SampleCoverage {
  /**
   * @brief Coverage of one report.
   * @param res Distance report.
   * @param solid Whether the report takes the solid AA path.
   * @return Coverage in [0, 1]; 0 outside the path's reach.
   */
  float operator()(const SDF::DistanceResult &res, bool solid) const {
    constexpr float PIXEL_WIDTH = 2.0f * math::PI_F / W;
    if (solid)
      return res.dist < PIXEL_WIDTH ? solid_coverage(res.dist, PIXEL_WIDTH)
                                    : 0.0f;
    return SDF::stroke_coverage(res.dist, res.size);
  }
};

/**
 * @brief A report already evaluated, presented as a shape of fixed solidity.
 * @tparam SOLID Whether the report takes the solid AA path.
 */
template <bool SOLID> struct ResolvedSample {
  static constexpr bool is_solid = SOLID; ///< The report's AA path.
  const SDF::DistanceResult &result;      ///< The evaluated report.

  /**
   * @brief Writes the evaluated report.
   * @tparam ComputeUVs Ignored; the report already carries its registers.
   * @param res Output; may alias result.
   */
  template <bool ComputeUVs>
  void distance(const math::Vector &, SDF::DistanceResult &res) const {
    res = result;
  }
};

template <int W, int H, bool ComputeUVs, typename PipelineT, typename ShapeT,
          typename ShaderFn>
int process_mixed_pixel(int x, int y, const math::Vector &p,
                        PipelineT &pipeline, Canvas &canvas,
                        const ShapeT &shape, const ShaderFn &fragment_shader,
                        bool debug_bb, SDF::DistanceResult &result_scratch,
                        Fragment &frag_scratch, int max_run, float block_y,
                        float block_turn);

/**
 * @brief Shared per-pixel evaluation body inlined into process_pixel callers.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam ComputeUVs Whether to compute UV coordinates during distance eval.
 * @tparam PipelineT Plotting pipeline type.
 * @tparam Probe Distance evaluator type (SDF::DirectDistance or prepared probe).
 * @tparam ShaderFn Fragment shader callable type.
 * @param x Column index.
 * @param y Row index.
 * @param p Normalized direction vector for (x, y).
 * @param pipeline Plotting pipeline receiving final colors.
 * @param canvas Destination canvas.
 * @param shape SDF shape.
 * @param fragment_shader Shader invoked per covered pixel.
 * @param debug_bb When true, draws diagnostic debug tint across bounds.
 * @param result_scratch Scratch distance result reused across pixels.
 * @param frag_scratch Scratch fragment reused across pixels.
 * @param max_run Columns offered by the scanline walker.
 * @param probe Prepared distance probe.
 * @param block_y Cosine of the row's colatitude, or > 1 to use @p p.y.
 * @param block_turn Angular turn across @p max_run columns.
 * @return Columns consumed (1 or @p max_run).
 */
template <int W, int H, bool ComputeUVs = true, typename PipelineT,
          typename Probe = SDF::DirectDistance,
          typename ShaderFn = FragmentShaderRef>
HS_HOT_INLINE inline int
process_pixel_body(int x, int y, const math::Vector &p, PipelineT &pipeline,
                   Canvas &canvas, const auto &shape,
                   const ShaderFn &fragment_shader, bool debug_bb,
                   SDF::DistanceResult &result_scratch, Fragment &frag_scratch,
                   int max_run = 1, const Probe &probe = {},
                   float block_y = 2.0f, float block_turn = 0.0f) {
  if constexpr (SDF::mixed_solidity<std::remove_cvref_t<decltype(shape)>>) {
    static_assert(std::is_same_v<Probe, SDF::DirectDistance>);
    return process_mixed_pixel<W, H, ComputeUVs>(
        x, y, p, pipeline, canvas, shape, fragment_shader, debug_bb,
        result_scratch, frag_scratch, max_run, block_y, block_turn);
  }
  probe.template distance<ComputeUVs>(shape, p, result_scratch);

  float d = result_scratch.dist;
  constexpr float PIXEL_WIDTH = 2.0f * math::PI_F / W;
  constexpr bool SOLID = std::remove_cvref_t<decltype(shape)>::is_solid;
  float threshold = SOLID ? PIXEL_WIDTH : 0.0f;

  // Strokes never splat: their coverage varies inside the band, so only the
  // all-clear case consumes the block.
  int span = 1;
  if constexpr (pole_lod_blocks<decltype(shape)>) {
    if (max_run > 1 && !debug_bb) {
      const float block_slack = [&] {
        if constexpr (requires { probe.threshold; })
          return 0.0f;
        else
          return pole_lod_block_slack<W>(
              max_run, block_y > 1.0f ? p.y : block_y, shape, block_turn);
      }();
      const BlockSettle settle = pole_lod_settle_with_slack<SOLID>(
          d, threshold, block_slack, shape, probe);
      if (settle == BlockSettle::CLEAR)
        return max_run;
      if (settle == BlockSettle::INTERIOR)
        span = max_run;
    }
  }

  constexpr bool COLUMN_SHADER = std::is_same_v<ShaderFn, ColumnShader>;
  if constexpr (SOLID) {
    float alpha = 1.0f;
    if (!solid_admit<W>(d, alpha) && !debug_bb)
      return span;
    bool per_column = false;
    if constexpr (COLUMN_SHADER)
      per_column = fragment_shader.reads_time;
    shade_solid_span<W, COLUMN_SHADER, false, false>(
        pipeline, canvas, x, x, span, y, p, result_scratch, frag_scratch,
        fragment_shader, alpha, per_column, debug_bb);
  } else if (debug_bb || d < threshold) {
    float alpha = SDF::stroke_coverage(d, result_scratch.size);
    if (!debug_bb && alpha <= MIN_ALPHA)
      return span;

    load_fragment(frag_scratch, result_scratch, p, alpha);
    if constexpr (COLUMN_SHADER) {
      if (fragment_shader.reads_time)
        fragment_shader(p, frag_scratch,
                        Spacetime::SamplingSurface<W>::time(x));
      else
        fragment_shader(p, frag_scratch);
    } else if constexpr (requires(const ShaderFn &fn, const math::Vector &pt,
                                  Fragment &frag,
                                  float t) { fn(pt, frag, t); }) {
      fragment_shader(p, frag_scratch, Spacetime::SamplingSurface<W>::time(x));
    } else {
      fragment_shader(p, frag_scratch);
    }
    if (debug_bb) {
      frag_scratch.color.color = debug_tint(frag_scratch.color.color);
      frag_scratch.color.alpha = 1.0f;
      alpha = 1.0f;
    }
    if (frag_scratch.color.alpha > MIN_ALPHA)
      pipeline.plot(canvas, x, y, frag_scratch.color.color, frag_scratch.age,
                    frag_scratch.color.alpha * alpha);
  }
  return span;
}

/**
 * @brief Processes a single pixel for rasterization: evaluates the shape SDF,
 *        computes anti-aliased coverage, runs the fragment shader, and plots.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam ComputeUVs Whether to compute UV coordinates during distance eval.
 * @tparam PipelineT Plotting pipeline type. Pass Scan::ScanRef to erase the sink.
 * @tparam Probe Prepared distance evaluator.
 * @tparam ShaderFn Erased shader form: FragmentShaderRef, or ColumnShader,
 *         whose time-aware form runs once per offered column at that
 *         column's sweep time.
 * @param x Column index in [0, W).
 * @param y Row index in [0, H).
 * @param p World-space unit vector for the pixel center.
 * @param pipeline Plotting pipeline receiving the final color.
 * @param canvas Destination canvas.
 * @param shape SDF shape providing distance<ComputeUVs>().
 * @param fragment_shader Shader invoked to color the fragment.
 * @param debug_bb When true, forces plotting and tints the bounding box.
 * @param result_scratch Reused DistanceResult scratch (avoids per-pixel alloc).
 * @param frag_scratch Reused Fragment scratch (avoids per-pixel alloc).
 * @param max_run Columns [x, x+max_run) offered by the scan; see scan_region.
 * @param probe Optional prepared distance evaluator and row certificate.
 * @param block_y Cosine of the row's colatitude, sizing a block's slack; above
 *        1, @p p's y stands in, which is that cosine at the fixed meridian.
 * @param block_turn Arc the evaluated directions turn across the block, beyond
 *        the row's own arc, as under a per-column rotated basis.
 * @return Columns consumed: max_run when the probe at x decided the whole
 *         offer (all clear, or a solid interior shaded once and splatted, or
 *         once per column for a time-aware shader), else 1.
 * @details The shader is type-erased; the pipeline type
 * is deduced from the caller and specializes the pixel body.
 */
template <int W, int H, bool ComputeUVs = true, typename PipelineT,
          typename Probe = SDF::DirectDistance,
          typename ShaderFn = FragmentShaderRef>
inline int process_pixel(int x, int y, const math::Vector &p,
                         PipelineT &pipeline, Canvas &canvas, const auto &shape,
                         const ShaderFn &fragment_shader, bool debug_bb,
                         SDF::DistanceResult &result_scratch,
                         Fragment &frag_scratch, int max_run = 1,
                         const Probe &probe = {}, float block_y = 2.0f,
                         float block_turn = 0.0f) {
  return process_pixel_body<W, H, ComputeUVs>(
      x, y, p, pipeline, canvas, shape, fragment_shader, debug_bb,
      result_scratch, frag_scratch, max_run, probe, block_y, block_turn);
}

/**
 * @brief Cached-FLASH pixel kernel sibling of process_pixel.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam ComputeUVs Whether to compute UV coordinates during distance eval.
 * @tparam PipelineT Plotting pipeline type.
 * @tparam Probe Distance evaluator type (SDF::DirectDistance or prepared probe).
 * @tparam ShaderFn Fragment shader callable type.
 * @param x Column index.
 * @param y Row index.
 * @param p Normalized direction vector for (x, y).
 * @param pipeline Plotting pipeline receiving final colors.
 * @param canvas Destination canvas.
 * @param shape SDF shape.
 * @param fragment_shader Shader invoked per covered pixel.
 * @param debug_bb When true, draws diagnostic debug tint across bounds.
 * @param result_scratch Scratch distance result reused across pixels.
 * @param frag_scratch Scratch fragment reused across pixels.
 * @param max_run Columns offered by the scanline walker.
 * @param probe Prepared distance probe.
 * @param block_y Cosine of the row's colatitude, or > 1 to use @p p.y.
 * @param block_turn Angular turn across @p max_run columns.
 * @return Columns consumed (1 or @p max_run).
 */
template <int W, int H, bool ComputeUVs = true, typename PipelineT,
          typename Probe = SDF::DirectDistance,
          typename ShaderFn = FragmentShaderRef>
HS_HOT_FLASH_MEMBER int
process_pixel_flash(int x, int y, const math::Vector &p, PipelineT &pipeline,
                    Canvas &canvas, const auto &shape,
                    const ShaderFn &fragment_shader, bool debug_bb,
                    SDF::DistanceResult &result_scratch, Fragment &frag_scratch,
                    int max_run = 1, const Probe &probe = {},
                    float block_y = 2.0f, float block_turn = 0.0f) {
  return process_pixel_body<W, H, ComputeUVs>(
      x, y, p, pipeline, canvas, shape, fragment_shader, debug_bb,
      result_scratch, frag_scratch, max_run, probe, block_y, block_turn);
}

/**
 * @brief process_pixel for a shape of mixed solidity.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam ComputeUVs Whether to compute UV coordinates during distance eval.
 * @tparam PipelineT Plotting pipeline type.
 * @tparam ShapeT Shape type; SDF::mixed_solidity holds.
 * @tparam ShaderFn Erased shader form, as for process_pixel.
 * @param x,y,p,pipeline,canvas,shape,fragment_shader,debug_bb See
 *        process_pixel.
 * @param result_scratch,frag_scratch,max_run,block_y,block_turn See
 *        process_pixel.
 * @return Columns consumed: max_run when the probe clears the whole offer,
 *         else 1.
 * @details The winning leaf, chosen by SampleCoverage, is shaded through its
 * own AA path. Either leaf may win elsewhere in a pole-LOD block, so a block
 * settles only when clear of the solid reach and never as interior.
 */
template <int W, int H, bool ComputeUVs, typename PipelineT, typename ShapeT,
          typename ShaderFn>
int process_mixed_pixel(int x, int y, const math::Vector &p,
                        PipelineT &pipeline, Canvas &canvas,
                        const ShapeT &shape, const ShaderFn &fragment_shader,
                        bool debug_bb, SDF::DistanceResult &result_scratch,
                        Fragment &frag_scratch, int max_run, float block_y,
                        float block_turn) {
  const bool solid = SDF::distance_solidity<ComputeUVs>(
      shape, p, result_scratch, SampleCoverage<W>{});
  if constexpr (pole_lod_blocks<ShapeT>) {
    if (max_run > 1 && !debug_bb) {
      constexpr float PIXEL_WIDTH = 2.0f * math::PI_F / W;
      const float block_slack = pole_lod_block_slack<W>(
          max_run, block_y > 1.0f ? p.y : block_y, shape, block_turn);
      if (pole_lod_settle_with_slack<false>(result_scratch.dist, PIXEL_WIDTH,
                                            block_slack,
                                            shape) == BlockSettle::CLEAR)
        return max_run;
    }
  }
  if (solid)
    return process_pixel<W, H, ComputeUVs>(
        x, y, p, pipeline, canvas, ResolvedSample<true>{result_scratch},
        fragment_shader, debug_bb, result_scratch, frag_scratch);
  return process_pixel<W, H, ComputeUVs>(
      x, y, p, pipeline, canvas, ResolvedSample<false>{result_scratch},
      fragment_shader, debug_bb, result_scratch, frag_scratch);
}

/**
 * @brief Wraps, sorts and coalesces a row's column spans into integer runs.
 * @tparam W Canvas width in pixels.
 * @tparam IntervalBufT Source span buffer type.
 * @tparam NormBufT Seam-split scratch buffer type; holds 2 spans per source span.
 * @param intervals Source spans in fractional column units; one of length >= W
 *        normalizes to the full row instead of seam-splitting.
 * @param norm Scratch, cleared here, receiving coalesced integer column runs.
 * @details Starts wrap into [0, W) and seam-crossing spans split, so the sweep
 * sees sorted, non-wrapping input. Runs are monotone and disjoint, so a shared
 * fractional column is painted once; a run may be empty (x1 == x2).
 */
template <int W, typename IntervalBufT, typename NormBufT>
HS_NOINLINE_NOCLONE inline void coalesce_spans(const IntervalBufT &intervals,
                                               NormBufT &norm) {
  norm.clear();
  SDF::normalize_intervals_to_range<W>(intervals, norm);
  SDF::sort_intervals_by_start(norm);

  int last_x2 = 0;
  size_t write = 0;
  const size_t count = norm.size();
  for (size_t read = 0; read < count; ++read) {
    const auto iv = norm[read];
    int x1 = static_cast<int>(floorf(iv.start));
    int x2 = static_cast<int>(ceilf(iv.end));
    // A zero-width interval (x1 == x2) still owns its pixel column; widen to
    // paint it.
    if (x1 == x2)
      x2++;
    if (x1 < 0)
      x1 = 0;
    if (x2 > W)
      x2 = W;
    if (x2 <= last_x2)
      continue;
    if (x1 < last_x2)
      x1 = last_x2;
    last_x2 = x2;
    norm[write++] = {static_cast<float>(x1), static_cast<float>(x2)};
  }
  while (norm.size() > write)
    norm.pop_back();
}

/**
 * @brief Splits a column run by the clip arc and emits the surviving pieces.
 * @tparam EmitFn Callable (int x1, int x2); an empty piece is its own no-op.
 * @param x1 First column of the run.
 * @param x2 One past the run's last column.
 * @param xc Column-arc clip.
 * @param emit Sink receiving each surviving piece.
 * @details A wrapping arc is [rs, W) ∪ [0, re); the two pieces are disjoint
 * (re <= rs) and emitted low piece first, so no column is emitted twice and
 * the pieces keep ascending column order.
 */
template <typename EmitFn>
__attribute__((always_inline)) inline void
clip_run(int x1, int x2, ClipRegion::XClip xc, EmitFn &&emit) {
  int lo[2], hi[2];
  int count = 1;
  if (!xc.active) {
    lo[0] = x1;
    hi[0] = x2;
  } else if (xc.wrap) {
    lo[0] = x1;
    hi[0] = std::min(x2, xc.re);
    lo[1] = std::max(x1, xc.rs);
    hi[1] = x2;
    count = 2;
  } else {
    lo[0] = std::max(x1, xc.rs);
    hi[0] = std::min(x2, xc.re);
  }
  for (int i = 0; i < count; ++i)
    emit(lo[i], hi[i]);
}

/** @brief Up to two non-empty column runs admitted by a clip arc. */
struct ClipPieces {
  int lo[2]{};   /**< First columns. */
  int hi[2]{};   /**< Exclusive end columns. */
  int count = 0; /**< Number of non-empty runs. */
};

/**
 * @brief Collects a clip arc's column runs in ascending order.
 * @tparam W Canvas width in pixels.
 * @param xc Column-arc clip.
 * @return Non-empty clipped pieces of [0, W).
 */
template <int W>
__attribute__((always_inline)) inline ClipPieces
clip_pieces(ClipRegion::XClip xc) {
  ClipPieces pieces;
  clip_run(0, W, xc, [&](int x1, int x2) {
    if (x1 >= x2)
      return;
    pieces.lo[pieces.count] = x1;
    pieces.hi[pieces.count] = x2;
    ++pieces.count;
  });
  return pieces;
}

/**
 * @brief Walks the canvas columns a clip arc admits, skipping the rest whole.
 * @tparam W Canvas width in pixels.
 * @tparam BodyFn Callable (int x).
 * @param xc Column-arc clip.
 * @param body Sink receiving each surviving column, in the same ascending order
 *        a per-column `clipped()` test would leave.
 */
template <int W, typename BodyFn>
__attribute__((always_inline)) inline void
walk_clip_columns(ClipRegion::XClip xc, BodyFn &&body) {
  auto [lo, hi, pieces] = clip_pieces<W>(xc);
  for (int i = 0; i < pieces; ++i)
    for (int x = lo[i]; x < hi[i]; ++x)
      body(x);
}

/**
 * @brief Walks the sweep times whose columns a clip arc admits.
 * @tparam W Even canvas width in pixels.
 * @tparam BodyFn Callable (int c, bool near, bool far).
 * @param xc Column-arc clip.
 * @param body Receives, in ascending order, each first-arm column `c` whose
 *        column `c` (near) or `c + W / 2` (far) the clip admits, with which of
 *        the two it admits.
 * @details Both columns are lit at `Spacetime::SamplingSurface<W>::time(c)`, so the
 * body can prepare state of that time once for both.
 */
template <int W, typename BodyFn>
__attribute__((always_inline)) inline void
walk_clip_column_times(ClipRegion::XClip xc, BodyFn &&body) {
  for (int c = 0; c < W / 2; ++c) {
    const bool near = !xc.clipped(c);
    const bool far = !xc.clipped(c + W / 2);
    if (near || far)
      body(c, near, far);
  }
}

/** @brief Up to four non-empty column runs admitted by a clip arc and a
 *         render-x window. */
struct WindowPieces {
  int lo[4]{};   /**< First columns. */
  int hi[4]{};   /**< Exclusive end columns. */
  int count = 0; /**< Number of non-empty runs. */
};

/**
 * @brief Collects the columns a clip arc and a render-x window both admit.
 * @tparam W Even canvas width in pixels.
 * @param xc Column-arc clip.
 * @param window Render-x window; an inactive one admits the whole clip arc.
 * @return Non-empty runs in ascending column order.
 */
template <int W>
__attribute__((always_inline)) inline WindowPieces
window_pieces(ClipRegion::XClip xc, const Spacetime::TimeWindow &window) {
  const ClipPieces clip = clip_pieces<W>(xc);
  WindowPieces pieces;
  for (int i = 0; i < clip.count; ++i)
    for (int arm = 0; arm < (window.active ? 2 : 1); ++arm) {
      const int lo = window.active
                         ? std::max(clip.lo[i], window.begin + arm * (W / 2))
                         : clip.lo[i];
      const int hi = window.active
                         ? std::min(clip.hi[i], window.end + arm * (W / 2))
                         : clip.hi[i];
      if (lo >= hi)
        continue;
      pieces.lo[pieces.count] = lo;
      pieces.hi[pieces.count] = hi;
      ++pieces.count;
    }
  return pieces;
}

/**
 * @brief walk_clip_columns() restricted to a render-x window.
 * @tparam W Even canvas width in pixels.
 * @tparam BodyFn Callable (int x).
 * @param xc Column-arc clip.
 * @param window Render-x window.
 * @param body Sink receiving each admitted column in ascending order.
 */
template <int W, typename BodyFn>
__attribute__((always_inline)) inline void
walk_window_columns(ClipRegion::XClip xc, const Spacetime::TimeWindow &window,
                    BodyFn &&body) {
  const WindowPieces pieces = window_pieces<W>(xc, window);
  for (int i = 0; i < pieces.count; ++i)
    for (int x = pieces.lo[i]; x < pieces.hi[i]; ++x)
      body(x);
}

/**
 * @brief walk_window_columns() over runs collected once, for a large
 *        always-inline body.
 * @tparam BodyFn Callable (int x).
 * @param pieces Runs from window_pieces().
 * @param body Sink receiving each admitted column, in the same order
 *        walk_window_columns() visits them.
 * @details Walks every run in one loop, so the body is emitted once.
 */
template <typename BodyFn>
__attribute__((always_inline)) inline void
walk_pieces_once(const WindowPieces &pieces, BodyFn &&body) {
  if (pieces.count == 0)
    return;
  int piece = 0;
  int x = pieces.lo[0];
  int end = pieces.hi[0];
  for (;;) {
    if (x == end) {
      if (++piece == pieces.count)
        return;
      x = pieces.lo[piece];
      end = pieces.hi[piece];
    }
    body(x);
    ++x;
  }
}

/**
 * @brief Turns one row's emitted spans into clipped integer column runs.
 * @tparam W Canvas width in pixels.
 * @tparam IntervalBufT Source span buffer type.
 * @tparam NormBufT Seam-split scratch buffer; holds 2 spans per source span.
 * @tparam EmitFn Callable (int x1, int x2) receiving each run.
 * @param handled False when the producer declined the row, which paints it
 *                whole; the spans are then ignored.
 * @param intervals The row's emitted spans, in fractional column units.
 * @param norm Scratch for the seam split; clobbered.
 * @param xc Column-arc clip applied to every run before it is emitted.
 * @param emit Sink receiving clipped pieces; empty pieces are no-ops.
 * @details With a non-wrapping clip, non-empty runs arrive in ascending column
 * order; a wrapping clip gives no global ordering across callbacks.
 */
template <int W, typename IntervalBufT, typename NormBufT, typename EmitFn>
__attribute__((always_inline)) inline void
emit_row_runs(bool handled, const IntervalBufT &intervals, NormBufT &norm,
              ClipRegion::XClip xc, EmitFn &&emit) {
  if (!handled) {
    norm.clear();
    norm.push_back({0.0f, static_cast<float>(W)});
  } else {
    if (intervals.is_empty())
      return;

    // A single span of length >= W paints every column.
    bool full_row = false;
    for (const auto &iv : intervals) {
      if (iv.end - iv.start >= static_cast<float>(W)) {
        full_row = true;
        break;
      }
    }
    if (full_row) {
      norm.clear();
      norm.push_back({0.0f, static_cast<float>(W)});
    } else {
      coalesce_spans<W>(intervals, norm);
    }
  }

  for (const auto &run : norm)
    clip_run(static_cast<int>(run.start), static_cast<int>(run.end), xc, emit);
}

/** Capacity of scan_region's per-row emission buffer for a producer that
 *  names none through WideSpans. */
inline constexpr size_t TOP_SPAN_CAP = 2 * SDF::INTERVAL_SPAN_CAP + 2;

/**
 * @brief An interval producer that may emit more spans per row than
 *        TOP_SPAN_CAP.
 * @tparam CAP Most spans the producer emits in one row.
 * @tparam Fn Producer, as scan_region's get_intervals.
 */
template <size_t CAP, typename Fn> struct WideSpans {
  Fn fn; ///< Wrapped producer.
  /**
   * @brief Forwards one row to the producer.
   * @tparam OutFn Sink type.
   * @param y Row index.
   * @param out Sink accepting (float start, float end).
   * @return The producer's result.
   */
  template <typename OutFn>
  HS_HOT_INLINE bool operator()(int y, OutFn &&out) const {
    return fn(y, out);
  }
};

/** Per-row span capacity scan_region gives a producer. */
template <typename Fn> inline constexpr size_t span_capacity = TOP_SPAN_CAP;
/** A WideSpans producer gets the capacity it names. */
template <size_t CAP, typename Fn>
inline constexpr size_t span_capacity<WideSpans<CAP, Fn>> = CAP;

/**
 * @brief Gives an interval producer the per-row span capacity it needs.
 * @tparam SPANS Most spans the producer emits in one row.
 * @tparam Fn Producer type.
 * @param fn Producer, as scan_region's get_intervals.
 * @return @p fn when TOP_SPAN_CAP holds SPANS, else @p fn wrapped in
 *         WideSpans.
 */
template <size_t SPANS, typename Fn> HS_HOT_INLINE auto spans_for(Fn fn) {
  if constexpr (SPANS <= TOP_SPAN_CAP)
    return fn;
  else
    return WideSpans<SPANS, Fn>{fn};
}

/**
 * @brief Body of scan_region, for the fixed meridian or column-time state.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam COLUMN_TIME Whether the walk reads @p time.
 * @tparam INLINE_WALK Whether the column walk inlines into the row loop, so a
 *         FLASH variant takes it along; otherwise it is one out-of-line call
 *         per run in the default section (ITCM on Teensy), even under a FLASH
 *         variant.
 * @tparam IntervalFn Callable producing per-row longitude intervals.
 * @tparam PixelFn Callable invoked per visited pixel.
 * @tparam ReachFn Optional callable invoked before reading a column basis.
 * @param y_min First row to scan (inclusive).
 * @param y_max Last row to scan (inclusive).
 * @param get_intervals See scan_region.
 * @param pixel_fn See scan_region.
 * @param xc Column-arc clip.
 * @param time Column-time state, read only with COLUMN_TIME: a rotated basis
 *        supplies p, and a birth fraction skips the columns lit before it.
 *        Each arm is walked separately, so no pole-LOD block spans an arm
 *        boundary.
 * @param scratch Arena holding the per-row interval buffers for the scan.
 * @param reach Optional callable (int x), invoked under COLUMN_TIME before
 *        column x's basis entries are read for a pixel.
 */
template <int W, int H, bool COLUMN_TIME, bool INLINE_WALK, typename IntervalFn,
          typename PixelFn, typename ReachFn = std::nullptr_t>
HS_HOT_INLINE inline void
scan_region_body(int y_min, int y_max, IntervalFn &get_intervals,
                 PixelFn &pixel_fn, ClipRegion::XClip xc,
                 const Scan::ColumnBasis *time, Arena &scratch,
                 ReachFn reach = {}) {
  if (!math::TrigLUT<W, H>::initialized)
    math::TrigLUT<W, H>::init();

  // Scratch arena owns row intervals; seam splitting needs twice their capacity.
  ScratchScope scope(scratch);
  using IntervalBuf =
      SDF::SpanBuffer<span_capacity<std::remove_cvref_t<IntervalFn>>>;
  using NormBuf = SDF::SpanBuffer<2 * IntervalBuf::CAPACITY>;
  static_assert(sizeof(IntervalBuf) + sizeof(NormBuf) <= DEFAULT_SCRATCH_B_SIZE,
                "scan_region's per-row span buffers exceed the scratch arena");
  auto &intervals = *scratch.make<IntervalBuf>();
  auto &norm = *scratch.make<NormBuf>();

  const float *cos_theta =
      math::TrigLUT<W, H>::cos_theta_data(); // cos via +W/4
  const float *sin_theta = math::TrigLUT<W, H>::sin_theta.data();
  [[maybe_unused]] const math::Vector *azimuth = nullptr;
  [[maybe_unused]] const math::Vector *up = nullptr;
  [[maybe_unused]] int birth_column = 0;
  if constexpr (COLUMN_TIME) {
    azimuth = time->azimuth;
    up = time->up;
    if (time->birth > 0.0f)
      birth_column =
          Spacetime::SamplingSurface<W>::first_column_at(time->birth);
  }
  const auto direction = [&](int x, float sp, float cp) HS_HOT_INLINE {
    if constexpr (COLUMN_TIME) {
      if constexpr (!std::is_same_v<ReachFn, std::nullptr_t>)
        reach(x);
      return column_direction<W>(azimuth, up, x, sp, cp, cos_theta, sin_theta);
    } else
      return math::Vector(sp * cos_theta[x], cp, sp * sin_theta[x]);
  };

  // A full block is offered as one call probed at its first column; a block
  // the run truncates is walked per column.
  auto walk_body = [&](int x1, int x2, int y, float sp, float cp, int stride)
                       HS_HOT_INLINE {
                         [[maybe_unused]] int next_block = x1;
                         if constexpr (Render::POLE_LOD_ENABLED)
                           if (stride > 1)
                             next_block = pole_lod_block_anchor(x1, stride);
                         for (int x = x1; x < x2; ++x) {
                           int offer = 1;
                           if constexpr (Render::POLE_LOD_ENABLED) {
                             if (stride > 1 && x == next_block) {
                               next_block += stride;
                               if (x + stride <= x2)
                                 offer = stride;
                             }
                           }
                           x += pixel_fn(x, y, direction(x, sp, cp), offer) - 1;
                         }
                       };
  [[maybe_unused]] auto walk = [&](int x1, int x2, int y, float sp, float cp,
                                   int stride) {
    walk_body(x1, x2, y, sp, cp, stride);
  };
  const auto run = [&](int x1, int x2, int y, float sp, float cp, int stride)
                       HS_HOT_INLINE {
                         if constexpr (INLINE_WALK)
                           walk_body(x1, x2, y, sp, cp, stride);
                         else
                           walk(x1, x2, y, sp, cp, stride);
                       };

  // Inverted range (y_min > y_max) is a no-op.
  for (int y = y_min; y <= y_max; ++y) {
    float sp = math::TrigLUT<W, H>::sin_phi[y];
    float cp = math::TrigLUT<W, H>::cos_phi[y];
    const int stride = pole_lod_run(sp);

    // Clear before the producer runs: a producer that emits and then returns
    // false must not leak spans into the next row.
    intervals.clear();
    bool handled = get_intervals(y, [&](float t1, float t2) HS_HOT_INLINE {
      SDF::push_interval(intervals, t1, t2);
    });

    emit_row_runs<W>(
        handled, intervals, norm, xc, [&](int x1, int x2) HS_HOT_INLINE {
          if constexpr (COLUMN_TIME) {
            // Each arm walks alone, so no block spans the jump in sweep
            // fraction at the arm boundary.
            const int ax1[2] = {std::max(x1, birth_column),
                                std::max(x1, W / 2 + birth_column)};
            const int ax2[2] = {std::min(x2, W / 2), x2};
            for (int arm = 0; arm < 2; ++arm)
              run(ax1[arm], ax2[arm], y, sp, cp, stride);
            return;
          }
          run(x1, x2, y, sp, cp, stride);
        });
  }
}

/**
 * @brief Shared pixel iteration utility for bounded spherical regions.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam IntervalFn Callable producing per-row longitude intervals.
 * @tparam PixelFn Callable invoked per visited pixel.
 * @param y_min First row to scan (inclusive).
 * @param y_max Last row to scan (inclusive).
 * @param get_intervals (int y, auto &out) -> bool. Pushes {float,float}
 *                      intervals via out(start, end). Returns true when the
 *                      row is handled (the pushed spans, possibly none, bound
 *                      it); false requests a full-row scan and must push
 *                      nothing.
 * @param pixel_fn (int wx, int y, const Vector &p, int max_run) -> int, offered
 *                 the columns [wx, wx+max_run) with p at column wx; returns how
 *                 many of them it consumed — max_run when the wx probe decided
 *                 the whole offer, else 1 (never 0).
 * @param xc Column-arc clip; pixel runs are intersected with the arc before
 *           walking, so pixel_fn is never called for a clipped column.
 * @param scratch Arena holding the per-row interval buffers for the scan.
 * @details Near-pole rows offer only full canvas-aligned blocks of
 * pole_lod_run(sin(phi)) columns; a block a clip or span edge truncates is
 * walked per column.
 *
 * Producer contract: endpoints are in fractional column units and need not lie
 * in [0,W); a span may straddle θ=0. A span of length >= W means the whole row.
 */
template <int W, int H, typename IntervalFn, typename PixelFn>
inline void scan_region(int y_min, int y_max, IntervalFn &&get_intervals,
                        PixelFn &&pixel_fn, ClipRegion::XClip xc = {},
                        Arena &scratch = scratch_arena_b) {
  scan_region_body<W, H, false, false>(y_min, y_max, get_intervals, pixel_fn,
                                       xc, nullptr, scratch);
}

/**
 * @brief scan_region along column-time state, placed with its caller.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam IntervalFn Callable producing per-row longitude intervals.
 * @tparam PixelFn Callable invoked per visited pixel.
 * @param y_min First row to scan (inclusive).
 * @param y_max Last row to scan (inclusive).
 * @param get_intervals See scan_region.
 * @param pixel_fn See scan_region.
 * @param xc Column-arc clip.
 * @param time Column-time state: a rotated basis supplies p, and a birth
 *        fraction skips the columns lit before it. Each arm is walked
 *        separately, so no pole-LOD block spans an arm boundary; a pixel
 *        function settling a block must add the basis's turn across it to
 *        its slack.
 * @param reach Optional callable (int x), invoked before column x's basis
 *        entries are read for a pixel.
 * @param scratch Arena holding the per-row interval buffers for the scan.
 */
template <int W, int H, typename IntervalFn, typename PixelFn,
          typename ReachFn = std::nullptr_t>
inline void
scan_region_column_time(int y_min, int y_max, IntervalFn &&get_intervals,
                        PixelFn &&pixel_fn, ClipRegion::XClip xc,
                        const Scan::ColumnBasis &time, ReachFn reach = {},
                        Arena &scratch = scratch_arena_b) {
  scan_region_body<W, H, true, false>(y_min, y_max, get_intervals, pixel_fn, xc,
                                      &time, scratch, reach);
}

/**
 * @brief scan_region placed in FLASH, for the scan variants the device seldom
 *        runs.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam COLUMN_TIME Whether the walk reads @p time.
 * @tparam IntervalFn Callable producing per-row longitude intervals.
 * @tparam PixelFn Callable invoked per visited pixel.
 * @tparam ReachFn Optional callable invoked before reading a column basis.
 * @param y_min First row to scan (inclusive).
 * @param y_max Last row to scan (inclusive).
 * @param get_intervals See scan_region.
 * @param pixel_fn See scan_region.
 * @param xc Column-arc clip.
 * @param time Column-time state, read only with COLUMN_TIME.
 * @param scratch Arena holding the per-row interval buffers for the scan.
 * @param reach Optional callable (int x) invoked before column x's basis read.
 * @details The fixed-meridian walk and its pixel body inline into the FLASH
 * row loop. A column-time walk stays one out-of-line call per run, in ITCM on
 * Teensy.
 */
template <int W, int H, bool COLUMN_TIME, typename IntervalFn, typename PixelFn,
          typename ReachFn = std::nullptr_t>
HS_HOT_FLASH_MEMBER void
scan_region_flash(int y_min, int y_max, IntervalFn &&get_intervals,
                  PixelFn &&pixel_fn, ClipRegion::XClip xc,
                  const Scan::ColumnBasis *time,
                  Arena &scratch = scratch_arena_b, ReachFn reach = {}) {
  scan_region_body<W, H, COLUMN_TIME, !COLUMN_TIME>(
      y_min, y_max, get_intervals, pixel_fn, xc, time, scratch, reach);
}

/**
 * @brief Computes bounding sphere y-range and per-row x intervals.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 */
template <int W, int H> struct BoundingSphere {
  int y_min; ///< First canvas row the cap can touch; inclusive and clamped.
  int y_max; ///< Last canvas row the cap can touch; inclusive and clamped.
  float center_column;  /**< Longitude of center in pixel units. */
  float cos_rho;        /**< cos of the cap's angular radius. */
  float cos_center_phi; /**< cos of the cap center's colatitude. */
  float sin_center_phi; /**< sin of the cap center's colatitude. */

  /**
   * @brief Constructs the bounding sphere clamped to the canvas rows.
   * @param center World-space unit vector at the sphere center.
   * @param bounds_radius Bounding radius in world units (sin of angular extent).
   */
  BoundingSphere(const math::Vector &center, float bounds_radius) {
    if (!math::TrigLUT<W, H>::initialized)
      math::TrigLUT<W, H>::init();
    float angular_radius = asinf(std::min(bounds_radius, 1.0f));
    center_column = math::vector_to_column<W>(center);
    float center_phi = acosf(hs::clamp(center.y, -1.0f, 1.0f));
    cos_rho = cosf(angular_radius);
    cos_center_phi = cosf(center_phi);
    sin_center_phi = sinf(center_phi);
    // Round the band outward (floor the top, ceil the bottom) so a fractional cap
    // edge keeps the fringe row it touches.
    y_min = std::max(0, static_cast<int>(floorf(
                            math::phi_to_y<H>(center_phi - angular_radius))));
    y_max = std::min(H - 1, static_cast<int>(ceilf(math::phi_to_y<H>(
                                center_phi + angular_radius))));
  }

  /**
   * @brief Pushes a single longitude interval for row y based on the span at
   *        that latitude.
   * @tparam OutFn Callable accepting (float start, float end) in pixel units.
   * @param y Row index in [0, H).
   * @param out Sink receiving the interval for this row.
   * @return Always true (an interval is always produced).
   */
  template <typename OutFn> bool get_intervals(int y, OutFn &&out) const {
    // Phi trig from the static LUT (bit-identical to sinf(y_to_phi(y))).
    float sin_phi = math::TrigLUT<W, H>::sin_phi[y];
    float cos_phi = math::TrigLUT<W, H>::cos_phi[y];
    float theta_span;
    // Exact cap longitude half-width at this row from the spherical law of cosines:
    // cos(dtheta) = (cos rho - cos phi cos phi_c) / (sin phi sin phi_c). denom <= 0
    // only at a pole (this row or the cap center), where the cap spans the whole
    // row; that branch also dodges the 0/0 → NaN → int-cast UB.
    float denom = sin_phi * sin_center_phi;
    float cos_dtheta =
        denom > 0.0f ? (cos_rho - cos_phi * cos_center_phi) / denom : -1.0f;
    if (cos_dtheta <= -1.0f) {
      theta_span = static_cast<float>(W);
    } else {
      float dtheta = acosf(cos_dtheta < 1.0f ? cos_dtheta : 1.0f);
      theta_span = dtheta * W / (2.0f * math::PI_F);
    }
    // +1 absorbs round-off at the span edges; the per-pixel test rejects extra
    // columns. Endpoints are not clamped to [0,W).
    int span = static_cast<int>(ceilf(theta_span)) + 1;
    int x_lo = std::min(W / 2, span);
    int x_hi = std::min((W + 1) / 2, span);
    out(center_column - x_lo, center_column + x_hi);
    return true;
  }
};

/**
 * @brief Intersects a shape's row band with the clip region's render rows.
 * @tparam BoundsT Bounds type exposing `y_min` and `y_max`.
 * @param bounds Shape vertical bounds.
 * @param cr Clip region of the destination canvas.
 * @param y_lo Receives the first row to scan, inclusive.
 * @param y_hi Receives the last row to scan, inclusive.
 * @return False when the intersection is empty and nothing should be scanned.
 */
template <typename BoundsT>
__attribute__((always_inline)) inline bool
clamp_rows_to_clip(const BoundsT &bounds, const ClipRegion &cr, int &y_lo,
                   int &y_hi) {
  y_lo =
      bounds.y_min > cr.render_y_start() ? bounds.y_min : cr.render_y_start();
  y_hi = bounds.y_max < cr.render_y_end() - 1 ? bounds.y_max
                                              : cr.render_y_end() - 1;
  return y_lo <= y_hi;
}

/**
 * @brief The bounds proxy a column-time scan builds for a shape.
 * @tparam ShapeT Shape type.
 * @details SDF::SweptProxy for a swept-bounded shape; the shape's own type,
 * never built, for one scanned in whole rows.
 */
template <typename ShapeT> struct SweptBoundsOf {
  using type = ShapeT; ///< Unbuilt placeholder.
};

/**
 * @brief The bounds proxy of a swept-bounded shape.
 * @tparam ShapeT SDF::SweptBounded shape type.
 */
template <SDF::SweptBounded ShapeT> struct SweptBoundsOf<ShapeT> {
  using type = SDF::SweptProxy<ShapeT>; ///< What swept() returns.
};

/**
 * @brief Whether a swept-bounded shape bounds itself by a cap it can
 *        re-centre.
 * @tparam ShapeT SDF::SweptBounded shape type.
 * @details `bounding_cap(axis, radius)` reports the cap, or false when none
 * bounds the shape; `moved(axis, arc)` returns a bounds proxy of the swept()
 * proxy's type, turned onto `axis` and swept by `arc`.
 */
template <typename ShapeT>
inline constexpr bool has_moved_bounds =
    requires(const ShapeT &shape, math::Vector &axis, float &radius) {
      { shape.bounding_cap(axis, radius) } -> std::same_as<bool>;
      { shape.moved(axis, 0.0f) } -> std::same_as<SDF::SweptProxy<ShapeT>>;
    };

/**
 * @brief Whether column-time state changes how a scan draws.
 * @param time Installed state, or null.
 * @return True for a rotated basis or a birth fraction.
 */
__attribute__((always_inline)) inline bool
column_time_active(const Scan::ColumnBasis *time) {
  return time && (time->azimuth || time->birth > 0.0f);
}

/**
 * @brief Scan::rasterize under active column-time state.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam ComputeUVs Whether to compute UV coordinates during distance eval.
 * @tparam PipelineT Plotting pipeline type.
 * @tparam ShapeT Shape type.
 * @param pipeline Plotting pipeline receiving the final colors.
 * @param canvas Destination canvas.
 * @param shape SDF shape built at the current endpoint.
 * @param fragment_shader Shader invoked per covered pixel; receives the
 *        rotated direction, and a time-aware one also its column's sweep
 *        fraction.
 * @param debug Whether to render the bounding box.
 * @param time Column-time state; one without a basis or birth fraction scans
 *        the fixed meridian.
 * @details Bounds come from the shape's cap turned to the time of the columns
 * that see it, else from its swept() proxy, else from whole rows of the swept
 * band. A drift is scanned through basis entries of the shape's own, the
 * frame's rotated by the drift still to come at each column, filled for each
 * column when the scan first reaches it.
 */
template <int W, int H, bool ComputeUVs, typename PipelineT, typename ShapeT>
inline void rasterize_column_time(PipelineT &pipeline, Canvas &canvas,
                                  const ShapeT &shape,
                                  ColumnShader fragment_shader, bool debug,
                                  const Scan::ColumnBasis &time) {
  int y_lo, y_hi;
  const auto &cr = source_clip<W, H>(pipeline, canvas);
  const auto xc = cr.x_clip();
  std::optional<ScratchScope> drift_scratch;
  std::optional<DriftColumns<W>> drifted;
  if (time.azimuth && math::dot(time.drift, time.drift) > 0.0f) {
    drift_scratch.emplace(scratch_arena_b);
    drifted.emplace(scratch_arena_b, time);
  }
  const Scan::ColumnBasis &view = drifted ? drifted->view : time;
  const float sweep = view.azimuth ? view.sweep_arc : 0.0f;
  using Proxy = typename SweptBoundsOf<ShapeT>::type;
  // A proxy of the shape's own type replaces it as the bounds source.
  constexpr bool SAME_TYPE = std::is_same_v<Proxy, ShapeT>;
  [[maybe_unused]] const ShapeT *bounds_shape = &shape;
  std::optional<Proxy> swept;
  bool full_rows = false;
  auto bounds = shape.template get_vertical_bounds<H>();
  if (sweep > 0.0f) {
    if constexpr (SDF::SweptBounded<ShapeT>) {
      if constexpr (has_moved_bounds<ShapeT>) {
        LitCap lit;
        math::Vector cap_axis;
        float cap_radius;
        if (shape.bounding_cap(cap_axis, cap_radius) &&
            lit_cap<W, H>(cap_axis, cap_radius, time, lit))
          swept.emplace(shape.moved(lit.axis, lit.arc));
      }
      if (!swept)
        swept.emplace(shape.swept(sweep));
      if constexpr (SAME_TYPE)
        bounds_shape = &*swept;
      bounds = swept->template get_vertical_bounds<H>();
    } else {
      full_rows = true;
      bounds = swept_rows<H>(bounds, sweep);
    }
  }
  if (!clamp_rows_to_clip(bounds, cr, y_lo, y_hi))
    return;

  SDF::DistanceResult result_scratch;
  Fragment frag_scratch;
  auto probe = prepare_distance(shape);
  // A block of n columns spans n - 1 columns of sweep time.
  const float turn_per_column = view.sweep_rate / (W / 2);

  constexpr size_t SPANS = std::max(SDF::sdf_max_spans<ShapeT>::value,
                                    SDF::sdf_max_spans<Proxy>::value);
  scan_region_column_time<W, H>(
      y_lo, y_hi, spans_for<SPANS>([&](int y, auto &&out) {
        if (full_rows)
          return false;
        if constexpr (SAME_TYPE) {
          return bounds_shape->template get_horizontal_intervals<W, H>(y, out);
        } else {
          if (swept)
            return swept->template get_horizontal_intervals<W, H>(y, out);
          return shape.template get_horizontal_intervals<W, H>(y, out);
        }
      }),
      [&](int wx, int y, const math::Vector &p, int max_run) {
        // A prepared probe sizes its row's block slack without the turn, so
        // it walks every column.
        if constexpr (std::is_same_v<decltype(probe), SDF::DirectDistance>)
          return process_pixel<W, H, ComputeUVs>(
              wx, y, p, pipeline, canvas, shape, fragment_shader, debug,
              result_scratch, frag_scratch, max_run, probe,
              math::TrigLUT<W, H>::cos_phi[y],
              turn_per_column * static_cast<float>(max_run - 1));
        else
          return process_pixel<W, H, ComputeUVs>(
              wx, y, p, pipeline, canvas, shape, fragment_shader, debug,
              result_scratch, frag_scratch, 1, probe);
      },
      xc, view,
      [&](int x) HS_HOT_INLINE {
        if (drifted)
          drifted->reach(x);
      });
}

/**
 * @brief Scan::rasterize at the fixed meridian, placed in FLASH.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam ComputeUVs Whether to compute UV coordinates during distance eval.
 * @tparam PipelineT Plotting pipeline type.
 * @tparam ShapeT Shape type.
 * @param pipeline Plotting pipeline receiving the final colors.
 * @param canvas Destination canvas.
 * @param shape SDF shape.
 * @param fragment_shader Shader invoked per covered pixel.
 * @param debug Whether to render the bounding box.
 */
template <int W, int H, bool ComputeUVs, typename PipelineT, typename ShapeT>
HS_HOT_FLASH_MEMBER void
rasterize_fixed(PipelineT &pipeline, Canvas &canvas, const ShapeT &shape,
                FragmentShaderRef fragment_shader, bool debug) {
  int y_lo, y_hi;
  const auto &cr = source_clip<W, H>(pipeline, canvas);
  const auto xc = cr.x_clip();
  auto bounds = shape.template get_vertical_bounds<H>();
  if (!clamp_rows_to_clip(bounds, cr, y_lo, y_hi))
    return;

  SDF::DistanceResult result_scratch;
  Fragment frag_scratch;
  auto probe = prepare_distance(shape);

  scan_region_flash<W, H, false>(
      y_lo, y_hi,
      spans_for<SDF::sdf_max_spans<ShapeT>::value>(
          [&](int y, auto &&out) HS_HOT_INLINE {
            prepare_probe_row<W, H>(probe, shape, y, debug);
            return shape.template get_horizontal_intervals<W, H>(y, out);
          }),
      [&](int wx, int y, const math::Vector &p, int max_run) HS_HOT_INLINE {
        if constexpr (std::is_same_v<decltype(probe), SDF::DirectDistance>)
          return process_pixel<W, H, ComputeUVs>(
              wx, y, p, pipeline, canvas, shape, fragment_shader, debug,
              result_scratch, frag_scratch, max_run);
        else
          return process_pixel<W, H, ComputeUVs>(
              wx, y, p, pipeline, canvas, shape, fragment_shader, debug,
              result_scratch, frag_scratch, max_run, probe);
      },
      xc, nullptr);
}

/** @brief Checks the scan shape interface.
 * @tparam W,H Canvas dimensions.
 * @tparam ShapeT SDF shape type. */
template <int W, int H, typename ShapeT> consteval void require_scan_shape() {
  using Shape = std::remove_cvref_t<ShapeT>;
  static_assert(SDF::ScanShape<Shape, W, H>,
                "Scan shape must expose is_solid, get_vertical_bounds<H>(), "
                "get_horizontal_intervals<W, H>() and distance<ComputeUVs>()");
}

/**
 * @brief Column-time rasterizer placed in cached FLASH with a typed shader.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam ComputeUVs Whether to compute UV coordinates during distance eval.
 * @tparam PipelineT Plotting pipeline type whose world stages leave points
 *         unmoved.
 * @tparam ShapeT SDF shape type.
 * @tparam ShaderFn Typed fragment shader callable.
 * @param pipeline Plotting pipeline receiving the final colors.
 * @param canvas Destination canvas.
 * @param shape SDF shape.
 * @param fragment_shader Shader invoked per covered pixel (plain or timed).
 * @param debug Whether to render the bounding box.
 * @param time Column-time basis installed for the raster pass.
 * @details Runs Scan::rasterize's shape, canvas and pipeline checks, then
 * scans as rasterize_column_time does. The column walk, with the pixel body
 * inlined into it, is placed in ITCM on Teensy; see scan_region_flash.
 */
template <int W, int H, bool ComputeUVs, typename PipelineT, typename ShapeT,
          typename ShaderFn>
HS_HOT_FLASH_MEMBER void
rasterize_column_time_flash(PipelineT &pipeline, Canvas &canvas,
                            const ShapeT &shape, ShaderFn &&fragment_shader,
                            bool debug, const Scan::ColumnBasis &time) {
  static_assert(
      leaves_world_unmoved<PipelineT>,
      "a scan plots through world stages that move points only "
      "from a typed pipeline whose world stages Scan::pulls_back_world "
      "admits; pass the typed pipeline or a Scan::ScanRef");
  require_scan_shape<W, H, ShapeT>();
  check_canvas_dims<W, H>(canvas);
  check_pipeline_prepared(pipeline, canvas);
  int y_lo, y_hi;
  const auto &cr = source_clip<W, H>(pipeline, canvas);
  const auto xc = cr.x_clip();
  std::optional<ScratchScope> drift_scratch;
  std::optional<DriftColumns<W>> drifted;
  if (time.azimuth && math::dot(time.drift, time.drift) > 0.0f) {
    drift_scratch.emplace(scratch_arena_b);
    drifted.emplace(scratch_arena_b, time);
  }
  const Scan::ColumnBasis &view = drifted ? drifted->view : time;
  const float sweep = view.azimuth ? view.sweep_arc : 0.0f;
  using Proxy = typename SweptBoundsOf<ShapeT>::type;
  constexpr bool SAME_TYPE = std::is_same_v<Proxy, ShapeT>;
  [[maybe_unused]] const ShapeT *bounds_shape = &shape;
  std::optional<Proxy> swept;
  bool full_rows = false;
  auto bounds = shape.template get_vertical_bounds<H>();
  if (sweep > 0.0f) {
    if constexpr (SDF::SweptBounded<ShapeT>) {
      if constexpr (has_moved_bounds<ShapeT>) {
        LitCap lit;
        math::Vector cap_axis;
        float cap_radius;
        if (shape.bounding_cap(cap_axis, cap_radius) &&
            lit_cap<W, H>(cap_axis, cap_radius, time, lit))
          swept.emplace(shape.moved(lit.axis, lit.arc));
      }
      if (!swept)
        swept.emplace(shape.swept(sweep));
      if constexpr (SAME_TYPE)
        bounds_shape = &*swept;
      bounds = swept->template get_vertical_bounds<H>();
    } else {
      full_rows = true;
      bounds = swept_rows<H>(bounds, sweep);
    }
  }
  if (!clamp_rows_to_clip(bounds, cr, y_lo, y_hi))
    return;

  SDF::DistanceResult result_scratch;
  Fragment frag_scratch;
  auto probe = prepare_distance(shape);
  const float turn_per_column = view.sweep_rate / (W / 2);

  constexpr size_t SPANS = std::max(SDF::sdf_max_spans<ShapeT>::value,
                                    SDF::sdf_max_spans<Proxy>::value);
  scan_region_flash<W, H, true>(
      y_lo, y_hi, spans_for<SPANS>([&](int y, auto &&out) HS_HOT_INLINE {
        if (full_rows)
          return false;
        if constexpr (SAME_TYPE) {
          return bounds_shape->template get_horizontal_intervals<W, H>(y, out);
        } else {
          if (swept)
            return swept->template get_horizontal_intervals<W, H>(y, out);
          return shape.template get_horizontal_intervals<W, H>(y, out);
        }
      }),
      [&](int wx, int y, const math::Vector &p, int max_run) HS_HOT_INLINE {
        if constexpr (std::is_same_v<decltype(probe), SDF::DirectDistance>)
          return process_pixel_body<W, H, ComputeUVs>(
              wx, y, p, pipeline, canvas, shape, fragment_shader, debug,
              result_scratch, frag_scratch, max_run, probe,
              math::TrigLUT<W, H>::cos_phi[y],
              turn_per_column * static_cast<float>(max_run - 1));
        else
          return process_pixel_body<W, H, ComputeUVs>(
              wx, y, p, pipeline, canvas, shape, fragment_shader, debug,
              result_scratch, frag_scratch, 1, probe);
      },
      xc, &view, scratch_arena_b,
      [&](int x) HS_HOT_INLINE {
        if (drifted)
          drifted->reach(x);
      });
}

/**
 * @brief Walks the clip's rows over column runs, each pixel's direction pulled
 *        back through one copy of a pipeline's world stages.
 * @tparam W,H Canvas dimensions.
 * @tparam Pixels Scan::MappedPixels type.
 * @tparam BodyFn Callable `(int x, int y, const math::Vector &p)`.
 * @param pixels Per-pixel pullback of the selected copy.
 * @param canvas Destination canvas.
 * @param pieces Column runs walked in each row.
 * @param body Receives each pixel Scan::MappedPixels::pull() admits, with its
 *        pulled-back direction; @p pixels holds its stage inputs.
 */
template <int W, int H, typename Pixels, typename BodyFn>
HS_HOT_INLINE void scan_mapped(Pixels &pixels, const Canvas &canvas,
                               const WindowPieces &pieces, BodyFn &&body) {
  int y_lo, y_hi;
  if (!clamp_rows_to_clip(SDF::Bounds{0, H - 1}, canvas.clip(), y_lo, y_hi))
    return;
  if (!math::TrigLUT<W, H>::initialized)
    math::TrigLUT<W, H>::init();
  const float *cos_theta = math::TrigLUT<W, H>::cos_theta_data();
  const float *sin_theta = math::TrigLUT<W, H>::sin_theta.data();
  for (int y = y_lo; y <= y_hi; ++y) {
    const float sp = math::TrigLUT<W, H>::sin_phi[y];
    const float cp = math::TrigLUT<W, H>::cos_phi[y];
    walk_pieces_once(pieces, [&](int x) HS_HOT_INLINE {
      const math::Vector q(sp * cos_theta[x], cp, sp * sin_theta[x]);
      math::Vector p;
      if (pixels.pull(Spacetime::SamplingSurface<W>::index(x), q, p))
        body(x, y, p);
    });
  }
}

/** @brief A stroke's coverage band in its shape's space. */
struct SourceBand {
  math::SphericalCap outer; ///< Cap holding every covered direction.
  math::SphericalCap hole;  ///< Cap whose interior no covered direction enters.
};

/**
 * @brief The band a shape's stroke covers, when the shape reports one.
 * @tparam ShapeT Shape type.
 * @param shape Shape whose `band_caps(outer, hole)` bounds the directions its
 *        distance() reports inside the stroke.
 * @return The band, or none for a solid, a shape of mixed solidity, or one
 *         without `band_caps`.
 * @details A stroke covers a pixel only where its distance is negative, which
 * a positive stretch does not change, so the band bounds its pulled-back
 * pixels at any stretch.
 */
template <typename ShapeT>
std::optional<SourceBand> source_band(const ShapeT &shape) {
  if constexpr (!ShapeT::is_solid && !SDF::mixed_solidity<ShapeT> &&
                requires(math::SphericalCap &cap) {
                  shape.band_caps(cap, cap);
                }) {
    SourceBand band;
    shape.band_caps(band.outer, band.hole);
    return band;
  } else {
    return std::nullopt;
  }
}

/**
 * @brief The rows of one screen column a cap and a hole can reach.
 * @details Built from screen caps whose pixels pull back into a shape's band;
 * each test keeps MAPPED_CAP_SLACK on the inclusive side.
 */
struct MappedColumnBand {
  float outer_side = 0.0f;   ///< Outer axis along the column's azimuth.
  float outer_up = 0.0f;     ///< Outer axis Y component.
  float outer_floor = -2.0f; ///< Least cosine kept; below -1 keeps every row.
  float hole_side = 0.0f;    ///< Hole axis along the column's azimuth.
  float hole_up = 0.0f;      ///< Hole axis Y component.
  float hole_ceiling = 2.0f; ///< Greatest cosine kept; above 1 keeps every row.

  /**
   * @brief Whether a row of the column can reach the band.
   * @param sp,cp Sine and cosine of the row's colatitude.
   * @return False only where the pixel lies outside the outer cap or inside
   *         the hole by more than the slack.
   */
  HS_HOT_INLINE bool admits(float sp, float cp) const {
    return sp * outer_side + cp * outer_up >= outer_floor &&
           sp * hole_side + cp * hole_up <= hole_ceiling;
  }

  /**
   * @brief Narrows a row range to the rows the outer cap can reach.
   * @tparam H Canvas height in rows.
   * @param y_lo First row, inclusive; raised.
   * @param y_hi Last row, inclusive; lowered.
   * @details Takes the colatitudes where the column's great semicircle meets
   * the cap widened by a second slack, joined into one range, then rounds
   * outward to whole rows; admits() decides each row within it.
   */
  template <int H> void narrow_rows(int &y_lo, int &y_hi) const {
    const float radius = sqrtf(outer_side * outer_side + outer_up * outer_up);
    const float floor_cosine = outer_floor - MAPPED_CAP_SLACK;
    if (floor_cosine <= -radius)
      return;
    if (floor_cosine >= radius) {
      y_hi = y_lo - 1;
      return;
    }
    const float centre = atan2f(outer_side, outer_up);
    const float half = acosf(floor_cosine / radius);
    float north = math::PI_F, south = 0.0f;
    for (const float turn : {-2.0f * math::PI_F, 0.0f, 2.0f * math::PI_F}) {
      const float lo = fmaxf(centre - half + turn, 0.0f);
      const float hi = fminf(centre + half + turn, math::PI_F);
      if (lo <= hi) {
        north = fminf(north, lo);
        south = fmaxf(south, hi);
      }
    }
    if (north > south) {
      y_hi = y_lo - 1;
      return;
    }
    y_lo = std::max(y_lo, static_cast<int>(floorf(math::phi_to_y<H>(north))));
    y_hi = std::min(y_hi, static_cast<int>(ceilf(math::phi_to_y<H>(south))));
  }
};

/**
 * @brief The screen caps of one sweep time whose pixels pull back into a
 *        shape's band.
 */
struct MappedBandCaps {
  math::SphericalCap outer{}; ///< Screen image of the band's outer cap.
  math::SphericalCap hole{};  ///< Screen image of the band's hole.
  bool outer_mapped = false;  ///< Whether `outer` bounds the band.
  bool hole_mapped = false;   ///< Whether `hole` bounds the band.

  /**
   * @brief Maps a band through one sweep time's stages.
   * @tparam Pixels Scan::MappedPixels type.
   * @param pixels Per-pixel pullback of the selected copy.
   * @param band Shape-space band.
   * @param c First-arm column of the sweep time.
   * @details A cap covering the sphere, an empty one, or one the stages do
   * not map bounds nothing.
   */
  template <typename Pixels>
  HS_HOT_INLINE MappedBandCaps(const Pixels &pixels, const SourceBand &band,
                               int c)
      : outer(band.outer), hole(band.hole) {
    outer_mapped = outer.cosine > -1.0f && outer.cosine < 1.0f &&
                   pixels.display_cap(c, outer);
    hole_mapped = hole.cosine > -1.0f && hole.cosine < 1.0f &&
                  pixels.display_cap(c, hole);
  }

  /**
   * @brief The caps along one column of the sweep time.
   * @tparam W,H Canvas dimensions.
   * @param x Column on either arm.
   * @return The column's band.
   */
  template <int W, int H> HS_HOT_INLINE MappedColumnBand column(int x) const {
    MappedColumnBand out;
    const float cos_theta = math::TrigLUT<W, H>::cos_theta_data()[x];
    const float sin_theta = math::TrigLUT<W, H>::sin_theta[x];
    if (outer_mapped) {
      out.outer_side = outer.axis.x * cos_theta + outer.axis.z * sin_theta;
      out.outer_up = outer.axis.y;
      out.outer_floor = outer.cosine - MAPPED_CAP_SLACK;
    }
    if (hole_mapped) {
      out.hole_side = hole.axis.x * cos_theta + hole.axis.z * sin_theta;
      out.hole_up = hole.axis.y;
      out.hole_ceiling = hole.cosine + MAPPED_CAP_SLACK;
    }
    return out;
  }
};

/**
 * @brief Whether a column lies in one of a set of runs.
 * @param pieces Column runs.
 * @param x Column.
 * @return True when some run holds @p x.
 */
HS_HOT_INLINE inline bool pieces_hold(const WindowPieces &pieces, int x) {
  for (int i = 0; i < pieces.count; ++i)
    if (x >= pieces.lo[i] && x < pieces.hi[i])
      return true;
  return false;
}

/**
 * @brief Scans one copy of a pipeline's pulled-back world stages, one of them
 *        with a per-pixel inverse, column by column in sweep-time order.
 * @tparam W,H Canvas dimensions.
 * @tparam ComputeUVs Whether to compute UV coordinates during distance eval.
 * @tparam Pixels Scan::MappedPixels type.
 * @tparam Tail Stages after the pulled-back ones.
 * @tparam ShapeT Shape type.
 * @param pixels Per-pixel pullback of the selected copy.
 * @param tail Stages after the pulled-back ones.
 * @param canvas Destination canvas.
 * @param shape SDF shape in the first stage's input space.
 * @param fragment_shader Shader invoked per covered pixel with the shape-space
 *        direction.
 * @param debug Whether to render the scanned area.
 * @param pieces Column runs scanned.
 * @details The shape's distance is scaled by the stages' stretch at each
 * pixel, so its anti-aliased edge keeps its width on screen. Each sweep time
 * visits its first-arm column and then its second-arm column, each top to
 * bottom, so a time-aware shader sees each time in one run. A stroke with a
 * source_band() visits only the rows of each column whose pixels can pull
 * back into the band (MappedBandCaps); other shapes visit every clip row.
 */
template <int W, int H, bool ComputeUVs, typename Pixels, typename Tail,
          typename ShapeT>
HS_FLASH_MEMBER void rasterize_mapped(Pixels &pixels, Tail &tail,
                                      Canvas &canvas, const ShapeT &shape,
                                      ColumnShader fragment_shader, bool debug,
                                      const WindowPieces &pieces) {
  int y_lo, y_hi;
  if (!clamp_rows_to_clip(SDF::Bounds{0, H - 1}, canvas.clip(), y_lo, y_hi))
    return;
  if (!math::TrigLUT<W, H>::initialized)
    math::TrigLUT<W, H>::init();
  StretchedShape<ShapeT> stretched{shape, 1.0f};
  auto emit = pixels.sink(tail);
  SDF::DistanceResult result_scratch;
  Fragment frag_scratch;
  const std::optional<SourceBand> band = source_band(shape);
  const float *cos_theta = math::TrigLUT<W, H>::cos_theta_data();
  const float *sin_theta = math::TrigLUT<W, H>::sin_theta.data();
  for (int c = 0; c < W / 2; ++c) {
    const bool near = pieces_hold(pieces, c);
    const bool far = pieces_hold(pieces, c + W / 2);
    if (!near && !far)
      continue;
    std::optional<MappedBandCaps> caps;
    if (band)
      caps.emplace(pixels, *band, c);
    for (int arm = 0; arm < 2; ++arm) {
      if (!(arm ? far : near))
        continue;
      const int x = c + arm * (W / 2);
      MappedColumnBand rows;
      int first = y_lo, last = y_hi;
      if (caps) {
        rows = caps->template column<W, H>(x);
        rows.template narrow_rows<H>(first, last);
      }
      for (int y = first; y <= last; ++y) {
        const float sp = math::TrigLUT<W, H>::sin_phi[y];
        const float cp = math::TrigLUT<W, H>::cos_phi[y];
        if (!rows.admits(sp, cp))
          continue;
        const math::Vector q(sp * cos_theta[x], cp, sp * sin_theta[x]);
        math::Vector p;
        if (!pixels.pull(c, q, p))
          continue;
        stretched.stretch = pixels.stretch();
        process_pixel<W, H, ComputeUVs>(x, y, p, emit, canvas, stretched,
                                        fragment_shader, debug, result_scratch,
                                        frag_scratch);
      }
    }
  }
}

/** @brief Angular latitude band in a shape's source frame. */
struct SourceLatitude {
  float north = math::PI_F; ///< First colatitude in radians.
  float south = 0.0f;       ///< Last colatitude in radians.
};

/** @brief Bounds a pulled-back shape before clipping to visible display rows.
 * @tparam H Canvas height in rows.
 * @tparam Shape Source-space shape.
 * @param shape Shape or CSG node to bound.
 * @param geometry Conversion between row positions and colatitude.
 * @param pad Extra angular reach around child leaves.
 * @return Conservative source latitude band. */
template <int H, typename Shape>
SourceLatitude source_latitude(const Shape &shape,
                               const math::LatitudeGeometry &geometry,
                               float pad) {
  if constexpr (requires {
                  shape.a.template get_vertical_bounds<H>();
                  shape.b.template get_vertical_bounds<H>();
                }) {
    using A = std::remove_cvref_t<decltype(shape.a)>;
    using B = std::remove_cvref_t<decltype(shape.b)>;
    if constexpr (std::is_same_v<Shape, SDF::Subtract<A, B>>) {
      return source_latitude<H>(shape.a, geometry, pad);
    } else if constexpr (std::is_same_v<Shape, SDF::Union<A, B>> ||
                         std::is_same_v<Shape, SDF::SmoothUnion<A, B>> ||
                         std::is_same_v<Shape, SDF::Intersection<A, B>>) {
      if constexpr (std::is_same_v<Shape, SDF::SmoothUnion<A, B>>)
        pad += shape.k;
      const auto a = source_latitude<H>(shape.a, geometry, pad);
      const auto b = source_latitude<H>(shape.b, geometry, pad);
      if constexpr (std::is_same_v<Shape, SDF::Intersection<A, B>>)
        return {fmaxf(a.north, b.north), fminf(a.south, b.south)};
      return {fminf(a.north, b.north), fmaxf(a.south, b.south)};
    }
  }
  if constexpr (requires { shape.shape; }) {
    using Child = std::remove_cvref_t<decltype(shape.shape)>;
    if constexpr (std::is_same_v<Shape, SDF::AngularRepeat<Child>>)
      if (shape.folds_about_y())
        return source_latitude<H>(shape.shape, geometry, pad);
  }

  math::Vector axis;
  float radius;
  if constexpr (requires { shape.bounding_cap(axis, radius); })
    if (shape.bounding_cap(axis, radius)) {
      const float center = acosf(hs::clamp(axis.y, -1.0f, 1.0f));
      return {fmaxf(0.0f, center - radius - pad),
              fminf(math::PI_F, center + radius + pad)};
    }
  const auto bounds = shape.template get_vertical_bounds<H>();
  if (bounds.y_min > bounds.y_max && bounds.y_max >= 0 && bounds.y_min < H)
    return pad > 0.0f ? SourceLatitude{0.0f, math::PI_F} : SourceLatitude{};
  const float north =
      bounds.y_min <= 0 ? 0.0f : geometry.row_to_phi(bounds.y_min - 1);
  const float south = bounds.y_max >= H - 1
                          ? math::PI_F
                          : geometry.row_to_phi(bounds.y_max + 1);
  return {fmaxf(0.0f, north - pad), fminf(math::PI_F, south + pad)};
}

/**
 * @brief Scans a shape whose points a pipeline's leading world stages move,
 *        by pulling each pixel direction back through the stages.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam ComputeUVs Whether to compute UV coordinates during distance eval.
 * @tparam PipelineT Typed pipeline satisfying Scan::pulls_back_world.
 * @tparam ShapeT Shape type.
 * @param pipeline Pipeline whose leading world stages move the shape.
 * @param canvas Destination canvas.
 * @param shape SDF shape in the first stage's input space.
 * @param fragment_shader Shader invoked per covered pixel with the shape-space
 *        direction.
 * @param debug Whether to render the scanned area.
 * @details Each copy of the stages is scanned in turn; copies composite as
 * the stages' forward plots do, one after another. With rigid stages only,
 * the copy's inverses fold into a per-column basis over the canvas's
 * column-time state, and rows come from the shape's colatitude band turned
 * onto the screen, scanned whole; with a per-pixel inverse every pixel of the
 * clip is pulled back (rasterize_mapped()). Plots run through the stages after
 * the pulled-back ones, and recover each stage's input point where a stage
 * selects copies by position or leaves points unmoved.
 */
template <int W, int H, bool ComputeUVs, typename PipelineT, typename ShapeT>
HS_FLASH_MEMBER void
rasterize_pulled_back(PipelineT &pipeline, Canvas &canvas, const ShapeT &shape,
                      ColumnShader fragment_shader, bool debug) {
  using Chain = PullbackChain<W, H, PipelineT>;
  auto &tail = unmoved_tail(pipeline);
  using Tail = std::remove_reference_t<decltype(tail)>;
  const Scan::ColumnBasis *time = column_basis(tail, canvas);
  SourceLatitude band{};
  if constexpr (!pulls_back_per_pixel<PipelineT>) {
    const math::LatitudeGeometry geometry(H);
    band = source_latitude<H>(shape, geometry, 0.0f);
    if (band.north > band.south)
      return;
  }

  ScratchScope scope(scratch_arena_b);
  Chain &chain = *scratch_arena_b.make<Chain>(pipeline, scratch_arena_b);
  const int copies = chain.copies();
  for (int copy = 0; copy < copies; ++copy) {
    chain.select(canvas, copy);
    if constexpr (pulls_back_per_pixel<PipelineT>) {
      MappedPixels<W, H, Chain> pixels(chain, time);
      rasterize_mapped<W, H, ComputeUVs>(
          pixels, tail, canvas, shape, fragment_shader, debug,
          window_pieces<W>(canvas.clip().x_clip(), Spacetime::TimeWindow{}));
    } else {
      math::Vector axis;
      const Scan::ColumnBasis view = chain.fold(time, false, axis);
      const PulledBackShape<ShapeT> pulled{
          shape, turned_band_rows<H>(axis, band.north, band.south)};
      if constexpr (pulls_back_inputs<PipelineT>) {
        PulledBackSink<W, H, Chain, Tail> sink{chain, tail};
        rasterize_column_time<W, H, ComputeUVs>(sink, canvas, pulled,
                                                fragment_shader, debug, view);
      } else {
        rasterize_column_time<W, H, ComputeUVs>(tail, canvas, pulled,
                                                fragment_shader, debug, view);
      }
    }
  }
}

/**
 * @brief Main rasterization routine for SDF shapes.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam ComputeUVs Whether to compute UV coordinates during distance eval.
 * @tparam PipelineT Plotting pipeline type (deduced; pass a Scan::ScanRef to erase the sink).
 * @param pipeline Plotting pipeline receiving the final colors.
 * @param canvas Destination canvas.
 * @param shape SDF shape providing vertical bounds, horizontal intervals, and
 *              distance().
 * @param fragment_shader Shader invoked per covered pixel.
 * @param debug_bb When true, renders the bounding box for debugging.
 * @details Scans the bounding box, computes intervals, and executes the shader
 * for valid pixels. Under the canvas's column-time state the shape is
 * evaluated at each column's rotated basis and the shader receives that
 * direction; bounds come from the shape's cap turned to the time of the
 * columns that see it, else its swept() proxy, else whole rows of the swept
 * band. A pipeline led by world stages that move points
 * (Scan::pulls_back_world) is scanned by rasterize_pulled_back().
 */
template <int W, int H, bool ComputeUVs = true, typename PipelineT>
inline void rasterize(PipelineT &pipeline, Canvas &canvas, const auto &shape,
                      FragmentShaderRef fragment_shader,
                      bool debug_bb = false) {
  require_scan_shape<W, H, decltype(shape)>();

  check_canvas_dims<W, H>(canvas);
  check_pipeline_prepared(pipeline, canvas);
  check_fragment_shader(fragment_shader);
  bool effective_debug = debug_bb || canvas.debug();

  if constexpr (pulls_back_world<PipelineT>) {
    rasterize_pulled_back<W, H, ComputeUVs>(pipeline, canvas, shape,
                                            fragment_shader, effective_debug);
  } else {
    if (const Scan::ColumnBasis *time = column_basis(pipeline, canvas);
        column_time_active(time)) {
      rasterize_column_time<W, H, ComputeUVs>(
          pipeline, canvas, shape, fragment_shader, effective_debug, *time);
      return;
    }
    rasterize_fixed<W, H, ComputeUVs>(pipeline, canvas, shape, fragment_shader,
                                      effective_debug);
  }
}

/**
 * @brief Scan::rasterize with a shader that reads its column's sweep time.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam ComputeUVs Whether to compute UV coordinates during distance eval.
 * @tparam PipelineT Plotting pipeline type.
 * @param pipeline Plotting pipeline receiving the final colors.
 * @param canvas Destination canvas.
 * @param shape SDF shape.
 * @param fragment_shader Shader invoked per covered pixel with the sweep
 *        fraction of its column.
 * @param debug_bb When true, renders the bounding box for debugging.
 * @details With temporal sampling on, the scan takes the column-time path
 * under the canvas's column-time state, or along the fixed meridian without
 * one. With it off, the shader runs at the current endpoint, `u = 1`.
 */
template <int W, int H, bool ComputeUVs = true, typename PipelineT>
inline void rasterize(PipelineT &pipeline, Canvas &canvas, const auto &shape,
                      TimedShaderRef fragment_shader, bool debug_bb = false) {
  check_fragment_shader(fragment_shader);
  if (Spacetime::flat_surface()) {
    const auto at_endpoint = [&](const math::Vector &p, Fragment &f) {
      fragment_shader(p, f, 1.0f);
    };
    rasterize<W, H, ComputeUVs>(pipeline, canvas, shape, at_endpoint, debug_bb);
    return;
  }
  require_scan_shape<W, H, decltype(shape)>();
  check_canvas_dims<W, H>(canvas);
  check_pipeline_prepared(pipeline, canvas);
  if constexpr (pulls_back_world<PipelineT>) {
    rasterize_pulled_back<W, H, ComputeUVs>(
        pipeline, canvas, shape, fragment_shader, debug_bb || canvas.debug());
  } else {
    const Scan::ColumnBasis meridian;
    const Scan::ColumnBasis *time = column_basis(pipeline, canvas);
    rasterize_column_time<W, H, ComputeUVs>(
        pipeline, canvas, shape, fragment_shader, debug_bb || canvas.debug(),
        time ? *time : meridian);
  }
}

/**
 * @brief Rasterizes a solid SDF with a constant color and typed pipeline.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam SineDistance Use the shape's sine-domain angular distance.
 * @tparam PipelineT Plotting pipeline type.
 * @param pipeline Plotting pipeline receiving the final colors.
 * @param canvas Destination canvas.
 * @param shape Solid SDF shape providing bounds, intervals, and distance().
 * @param color Constant source color and alpha.
 * @param debug_bb When true, renders the bounding box for debugging.
 * @details Under the canvas's column-time state the shape is scanned as
 * Scan::rasterize scans it, with the angular distance in place of the sine
 * distance. This also applies to pipelines led by world stages that move
 * points (Scan::pulls_back_world).
 */
template <int W, int H, bool SineDistance = false, typename PipelineT>
HS_NOINLINE_NOCLONE inline void
rasterize_solid(PipelineT &pipeline, Canvas &canvas, const auto &shape,
                const Color4 &color, bool debug_bb = false) {
  static_assert(std::remove_cvref_t<decltype(shape)>::is_solid);
  static_assert(
      pulls_back_world<PipelineT> || leaves_world_unmoved<PipelineT>,
      "a scan plots through world stages that move points only "
      "from a typed pipeline whose world stages Scan::pulls_back_world "
      "admits; pass the typed pipeline or a Scan::ScanRef");
  require_scan_shape<W, H, decltype(shape)>();

  check_canvas_dims<W, H>(canvas);
  check_pipeline_prepared(pipeline, canvas);
  bool effective_debug = debug_bb || canvas.debug();
  const auto constant = [&](const math::Vector &, Fragment &f) {
    f.color = color;
    f.age = 0.0f;
  };
  if constexpr (pulls_back_world<PipelineT>) {
    if (effective_debug || color.alpha > MIN_ALPHA)
      rasterize_pulled_back<W, H, false>(pipeline, canvas, shape,
                                         FragmentShaderRef(constant),
                                         effective_debug);
    return;
  }
  if (const Scan::ColumnBasis *time = canvas.column_basis();
      column_time_active(time)) {
    if (!effective_debug && color.alpha <= MIN_ALPHA)
      return;
    rasterize_column_time<W, H, false>(pipeline, canvas, shape,
                                       FragmentShaderRef(constant),
                                       effective_debug, *time);
    return;
  }

  int y_lo, y_hi;
  const auto &cr = source_clip<W, H>(pipeline, canvas);
  const auto xc = cr.x_clip();
  auto bounds = shape.template get_vertical_bounds<H>();
  if (!clamp_rows_to_clip(bounds, cr, y_lo, y_hi) ||
      (!effective_debug && color.alpha <= MIN_ALPHA))
    return;

  SDF::DistanceResult result;
  constexpr float PIXEL_WIDTH = 2.0f * math::PI_F / W;
  auto probe = prepare_distance(shape);
  Pixel plot_color = color.color;
  if (effective_debug)
    plot_color = debug_tint(plot_color);
  scan_region<W, H>(
      y_lo, y_hi,
      spans_for<
          SDF::sdf_max_spans<std::remove_cvref_t<decltype(shape)>>::value>(
          [&](int y, auto &&out) {
            prepare_probe_row<W, H>(probe, shape, y, effective_debug);
            return shape.template get_horizontal_intervals<W, H>(y, out);
          }),
      [&](int x, int y, const math::Vector &p, int max_run) {
        if (effective_debug) {
          plot_span<false>(pipeline, canvas, x, max_run, y, plot_color, 0,
                           1.0f);
          return max_run;
        }

        float d;
        if constexpr (SineDistance) {
          d = shape.sine_distance(p);
        } else {
          if constexpr (requires {
                          probe.distance_for_solid(shape, p, result);
                        })
            probe.distance_for_solid(shape, p, result);
          else
            probe.template distance<false>(shape, p, result);
          d = result.dist;
        }

        // The color is constant, so a block the surface cannot cross is exact
        // whether skipped or splatted at full coverage; edge blocks stay
        // per-column.
        int span = 1;
        if constexpr (pole_lod_blocks<decltype(shape)>) {
          if (max_run > 1) {
            const BlockSettle settle = [&] {
              if constexpr (std::is_same_v<decltype(probe),
                                           SDF::DirectDistance>)
                return pole_lod_settle_block<W, true>(d, PIXEL_WIDTH, max_run,
                                                      p.y, shape);
              else
                return pole_lod_settle_with_slack<true>(d, PIXEL_WIDTH, 0.0f,
                                                        shape, probe);
            }();
            if (settle == BlockSettle::CLEAR)
              return max_run;
            if (settle == BlockSettle::INTERIOR)
              span = max_run;
          }
        }
        float coverage;
        if (solid_admit<W>(d, coverage))
          plot_span<false>(pipeline, canvas, x, span, y, plot_color, 0,
                           color.alpha * coverage);
        return span;
      },
      xc);
}

} // namespace Scan
