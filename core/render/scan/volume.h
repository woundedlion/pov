/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/math/scalar_kernels.h"
#include <array>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <utility>
#include "core/render/sdf.h"
#include "core/render/ray/march.h"
#include "core/render/shading.h"
#include "core/render/filter/pipeline.h"
#include "core/render/canvas.h"
#include "core/render/pipeline_ref.h"
#include "core/platform/platform.h"
#include "core/render/scan/column_basis.h"
#include "core/render/scan/raster.h"

/**
 * @file volume.h
 * @brief Scan::Volume: the raymarcher, and the TransformedVolume placement wrapper.
 */

namespace Scan {

HS_O3_BEGIN
/**
 * @brief Generic wrapper that places an SDF in world space via a center point
 *        and a rotation quaternion. Satisfies the Volume::draw shape concept.
 * @tparam Shape Underlying signed-distance shape type.
 * @details The quaternion q maps local→world: world_p = center +
 * rotate(local_p, q). ray_to_local applies its conjugate as a matrix.
 */
template <typename Shape> struct TransformedVolume {
  const Shape &sdf;    /**< Underlying SDF evaluated in local space. */
  math::Vector center; /**< World-space origin of the local frame. */
  math::RotationMatrix to_local; /**< World→local rotation. */

  /**
   * @brief Constructs the transform from a center and a local→world rotation.
   * @param sdf Underlying SDF, stored by reference; must outlive this transform.
   * @param center World-space origin of the local frame.
   * @param q Local→world rotation; its inverse is precomputed.
   */
  TransformedVolume(const Shape &sdf, const math::Vector &center,
                    const math::Quaternion &q)
      : sdf(sdf), center(center), to_local(q.conjugate()) {}

  TransformedVolume(const Shape &&, const math::Vector &,
                    const math::Quaternion &) = delete;

  /** @brief Forwards the SDF's trace precondition check, if it has one. */
  void check_trace_preconditions() const {
    if constexpr (requires { sdf.check_trace_preconditions(); })
      sdf.check_trace_preconditions();
  }

  /**
   * @brief Transforms a ray origin and direction from world to local space.
   * @param ro Ray origin in world space.
   * @param vd Ray direction in world space.
   * @return Pair of {local origin, local direction}.
   */
  std::pair<math::Vector, math::Vector>
  ray_to_local(const math::Vector &ro, const math::Vector &vd) const {
    return {to_local.apply(ro - center), to_local.apply(vd)};
  }

  /**
   * @brief Transforms only a ray origin from world to local space.
   * @param ro Ray origin in world space.
   * @return Local-space origin.
   */
  math::Vector origin_to_local(const math::Vector &ro) const {
    return to_local.apply(ro - center);
  }

  /**
   * @brief Evaluates the underlying SDF at a local-space point.
   * @param local_p Query point in local space.
   * @return Signed distance to the surface in local units.
   */
  float distance(const math::Vector &local_p) const {
    return sdf.distance(local_p);
  }
};

/**
 * @brief Per-column placement of one volume over an effect frame.
 * @tparam W Canvas width in columns.
 * @details Column `x` reads the entry of its sweep fraction `Spacetime::SamplingSurface<W>::index(x)`, so
 * opposing arms share a placement.
 */
template <int W> struct VolumeColumns {
  static constexpr int HALF = W / 2; ///< Distinct sweep fractions.

  /** @brief A volume's placement at one sweep fraction. */
  struct Column {
    math::Vector center;           ///< Bounds centre in LED space, unit length.
    math::RotationMatrix to_local; ///< World-to-local rotation.
    math::Vector local_vd;         ///< Ray direction `-center` in local space.
  };
  std::array<Column, HALF> columns; ///< Placement per sweep fraction.

  /**
   * @brief Places one sweep fraction.
   * @param column Sweep fraction index in [0, W / 2).
   * @param center Bounds centre, unit length.
   * @param q Local-to-world rotation, unit length.
   */
  HS_HOT_INLINE void set(int column, const math::Vector &center,
                         const math::Quaternion &q) {
    Column &c = columns[column];
    c.center = center;
    c.to_local = math::RotationMatrix(q.conjugate());
    c.local_vd = c.to_local.apply(-center);
  }

  /** @brief Angular radius of the cap covering every column placement.
   * @param center Endpoint bounds center.
   * @param radius Per-placement bounding radius.
   * @return Swept cap angle in radians. */
  float cap_angle(const math::Vector &center, float radius) const {
    float min_cos = 1.0f;
    for (const auto &column : columns)
      min_cos = fminf(min_cos, math::dot(column.center, center));
    return asinf(fminf(radius, 1.0f)) + acosf(hs::clamp(min_cos, -1.0f, 1.0f));
  }

  /** @brief Sine radius of the swept cap.
   * @param center Endpoint bounds center.
   * @param radius Per-placement bounding radius.
   * @return Radius used for volume bounds. */
  float cap_radius(const math::Vector &center, float radius) const {
    const float angle = cap_angle(center, radius);
    return angle < math::PI_F / 2.0f ? sinf(angle) : 1.0f;
  }

  /** @brief Sweep entries reachable by the volume march.
   * @param center Endpoint bounds center.
   * @param radius Per-placement bounding radius.
   * @return Inclusive first and last sweep indices, padded for interval rounding. */
  std::pair<int, int> read_columns(const math::Vector &center,
                                   float radius) const {
    int first, last;
    const float cap = cap_angle(center, radius) + math::RADIANS_PER_COLUMN<W>;
    lit_columns<W>(center, cap, 0.0f, first, last);
    return {first, last};
  }

  /**
   * @brief Placement a canvas column reads.
   * @param x Canvas column.
   * @return The entry of the column's sweep fraction.
   */
  const Column &at(int x) const {
    return columns[Spacetime::SamplingSurface<W>::index(x)];
  }
};

/**
 * @brief One-sided anti-aliasing coverage ramp for a volume edge.
 * @param dist Clearance at the sampled point, in world units.
 * @param hit_threshold Clearance at or below which coverage is full.
 * @param aa_width Clearance at which coverage reaches zero.
 * @return Quintic-smoothed coverage in [0, 1].
 * @details Requires aa_width > hit_threshold.
 */
__attribute__((always_inline)) inline float
volume_edge_coverage(float dist, float hit_threshold, float aa_width) {
  return math::quintic_kernel(1.0f - (dist - hit_threshold) /
                                         (aa_width - hit_threshold));
}

/**
 * @brief Raymarch volume renderer with orthographic projection.
 * @details The render loop is internal: callers provide a Shape with a
 * `float distance(const Vector&) const` method (evaluated per march step) and a
 * fragment shader evaluated once per shaded surface, up to twice per pixel.
 *
 * Coordinate-space contract:
 *   - Rays travel radially along `-bounds_center`, a unit vector in LED space.
 *   - Pixel positions project onto the plane perpendicular to that direction,
 *     then move backward along it to form the ray origins.
 *   - In a fixed draw, Filter::World::Orient rotates the output position
 *     passed to the canvas. Rays still follow the volume's placement.
 *   - Per-column draws use a `ScanRef` that leaves world positions unmoved
 *     or a typed pipeline supported by `Scan::pulls_back_world`.
 *   - Draws ignore the canvas column basis and any `TimeWindowScope`
 *     render-x window. Per-column placement comes from `VolumeColumns`
 *     and the pipeline's world stages.
 */
struct Volume {
  /** Fraction of the AA width admitting full coverage. */
  static constexpr float SOLID_FRACTION = 0.1f;
  /** Occluder-probe march steps. */
  static constexpr int PROBE_STEPS = 24;
  /** Probe steps taken at the near step floor before the far one applies. */
  static constexpr int PROBE_NEAR_STEPS = 6;
  /** Near probe step floor, as a fraction of the bounding radius. */
  static constexpr float PROBE_FLOOR_NEAR = 0.04f;
  /** Far probe step floor, as a fraction of the bounding radius. */
  static constexpr float PROBE_FLOOR_FAR = 0.12f;

  /**
   * @brief Sphere-traces a ray in local space, recording the closest approach
   *        to the first surface reached.
   * @param shape Volume shape providing distance().
   * @param local_ro Ray origin in local space.
   * @param local_vd Unit ray direction in local space.
   * @param bounds_radius Bounding sphere radius (past-the-back early-out).
   * @param max_steps Maximum sphere-tracing steps.
   * @param aa_width Clearance at which coverage reaches zero. Scales the
   *        hit threshold and bounds the silhouette-graze stop.
   * @param closest_local Output: local-space point of closest approach.
   * @return Signed distance at the closest approach (FLT_MAX if never sampled).
   * @details Inside the AA band, stops at the first rising local minimum (the
   * silhouette graze owning the pixel's coverage).
   *
   * Steps are overrelaxed by `Raycast::OVERRELAX_OMEGA` (Keinert et al.,
   * "Enhanced Sphere Tracing"). If a step's unbounding sphere misses its
   * predecessor's, the ray rewinds and finishes without overrelaxation.
   * The minimum step can still skip features thinner than that step.
   */
  template <typename Shape>
  static __attribute__((always_inline)) float
  trace_closest(const Shape &shape, const math::Vector &local_ro,
                const math::Vector &local_vd, float bounds_radius,
                int max_steps, float aa_width, math::Vector &closest_local) {
    HS_PROFILE_DEEP(vol_trace);
    return Raycast::closest_approach(shape, local_ro, local_vd,
                                     bounds_radius -
                                         math::dot(local_ro, local_vd),
                                     max_steps, aa_width, closest_local);
  }

  /**
   * @brief Result of probing behind an AA halo for an occluded surface.
   */
  struct Occluder {
    bool solid; /**< A solid surface sits behind the halo (behind is valid). */
    math::Vector behind; /**< Local-space hit point when solid, else the grazed
                        background edge's closest approach when soft > 0. */
    float distance;      /**< Signed distance at behind. */
    float
        soft; /**< Coverage of a grazed background edge, for the corner fill. */
  };

  /**
   * @brief Marches behind an AA-halo pixel to find any surface the foreground edge
   *        occludes.
   * @param shape Volume shape providing distance().
   * @param closest_local Local-space closest approach (probe seed).
   * @param local_vd Unit ray direction in local space.
   * @param bounds_radius Bounding sphere radius (probe reach + step floor).
   * @param hit_threshold Solid-hit distance threshold.
   * @param aa_width Clearance at which coverage reaches zero
   *        (soft-occlusion falloff scale).
   * @param seed_distance Distance at closest_local, or FLT_MAX to evaluate it.
   * @return An Occluder: a solid hit point to antialias the edge over, or a
   *         grazed edge's closest approach and coverage for the corner where
   *         two edges meet.
   */
  template <typename Shape>
  static __attribute__((always_inline)) Occluder probe_occluder(
      const Shape &shape, const math::Vector &closest_local,
      const math::Vector &local_vd, float bounds_radius, float hit_threshold,
      float aa_width, float seed_distance = FLT_MAX) {
    HS_PROFILE_DEEP(vol_probe);
    // March from the closest approach: a solid hit is a self-occlusion edge;
    // otherwise report a grazed background edge (local min of pd). Steps are
    // floored; the march ends at the bounding sphere's back face.
    math::Vector probe = closest_local;
    const float end_s = bounds_radius - math::dot(closest_local, local_vd);
    float prev = FLT_MAX;  // previous step's distance
    bool climbing = false; // pd has risen off the foreground graze
    float min_behind = FLT_MAX;
    math::Vector min_pos = closest_local;
    // Bracket samples around the running minimum, as offsets along the ray from
    // min_pos, for the parabolic refinement.
    float s = 0.0f, prev_s = 0.0f, min_s = 0.0f;
    float bef_s = 0.0f, bef_pd = FLT_MAX;
    float aft_s = 0.0f, aft_pd = FLT_MAX;
    bool need_aft = false;
    for (int i = 0; i < PROBE_STEPS; ++i) {
      // Stop at the back of the bounding sphere: nothing left to occlude this halo.
      if (s > end_s)
        break;
      float pd = (i == 0 && seed_distance != FLT_MAX) ? seed_distance
                                                      : shape.distance(probe);
      if (pd < hit_threshold)
        return {true, probe, pd, 0.0f}; // solid surface behind the edge
      if (need_aft) {
        aft_s = s;
        aft_pd = pd;
        need_aft = false;
      }
      if (pd > prev)
        climbing = true; // moving away from the foreground graze
      else if (climbing && pd < min_behind) {
        min_behind = pd; // descending toward a surface behind
        min_pos = probe;
        min_s = s;
        bef_s = prev_s;
        bef_pd = prev;
        need_aft = true;
        aft_pd = FLT_MAX;
      }
      prev = pd;
      prev_s = s;
      float floor = bounds_radius *
                    (i < PROBE_NEAR_STEPS ? PROBE_FLOOR_NEAR : PROBE_FLOOR_FAR);
      float step = fmaxf(pd * Raycast::STEP_SAFETY, floor);
      probe = Raycast::advance(probe, local_vd, step);
      s += step;
    }

    // One parabolic-interpolation step through the bracket refines the graze
    // minimum and can recover a thin solid chord the stride stepped over.
    if (min_behind < 2.0f * aa_width && bef_pd != FLT_MAX &&
        aft_pd != FLT_MAX) {
      float p = min_s - bef_s;
      float q = min_s - aft_s;
      float yb = bef_pd - min_behind;
      float ya = aft_pd - min_behind;
      float den = q * yb - p * ya;
      if (den < -1e-12f) {
        float ds = -0.5f * (q * q * yb - p * p * ya) / den;
        if (ds > -p && ds < -q) {
          const math::Vector rp = Raycast::advance(min_pos, local_vd, ds);
          float rpd = shape.distance(rp);
          if (rpd < min_behind) {
            min_behind = rpd;
            min_pos = rp;
          }
          if (min_behind < hit_threshold)
            return {true, min_pos, min_behind, 0.0f};
        }
      }
    }

    float soft = (min_behind < aa_width)
                     ? volume_edge_coverage(min_behind, hit_threshold, aa_width)
                     : 0.0f;
    return {false, min_pos, min_behind, soft};
  }

  /**
   * @brief Raymarches and shades a volume shape over its bounding sphere.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam Shape Volume shape satisfying the Shape concept.
   * @param pipeline Plotting pipeline receiving the final colors.
   * @param canvas Destination canvas.
   * @param bounds_center Bounding sphere center in physical LED space; must be
   *        a unit vector (on the canvas sphere).
   * @param bounds_radius Bounding sphere radius in world units, including
   *        the outward aa_width halo used by soft coverage.
   * @param shape Volume shape providing ray_to_local() and distance().
   * @param frag_fn Shader invoked once per shaded surface, up to twice per pixel.
   * @param max_steps Maximum sphere-tracing steps per ray.
   * @param aa_width Clearance in world units at which coverage reaches zero.
   * @details Fragment age is not forwarded; plots carry age 0.
   *
   * Shape concept
   * @code
   * std::pair<Vector, Vector> ray_to_local(const Vector &ro, const Vector &vd) const;
   * Vector origin_to_local(const Vector &ro) const;
   * float distance(const Vector &local_point) const;
   * void check_trace_preconditions() const; // optional
   * @endcode
   *
   * Fragments are plotted at pixel centers by integer coordinates, so the
   * pipeline receives no sub-pixel positions from this draw.
   */
  template <int W, int H, typename Shape>
  static void draw(PipelineRef pipeline, Canvas &canvas,
                   const math::Vector &bounds_center, float bounds_radius,
                   const Shape &shape, FragmentShaderRef frag_fn,
                   int max_steps = 15, float aa_width = 0.01f) {
    draw_fixed<W, H>(pipeline, canvas, bounds_center, bounds_radius, shape,
                     frag_fn, max_steps, aa_width);
  }

  /** @brief Draws per-column placements with a time-independent shader.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam Shape Volume shape.
   * @param pipeline Plotting pipeline that leaves world positions unmoved.
   * @param canvas Destination canvas.
   * @param bounds_center Bounding sphere centre at the current endpoint.
   * @param bounds_radius Bounding sphere radius.
   * @param shape Volume shape at the current endpoint.
   * @param frag_fn Shader invoked once per shaded surface, up to twice per pixel.
   * @param max_steps Maximum sphere-tracing steps per ray.
   * @param aa_width Clearance at which coverage reaches zero.
   * @param columns Per-column placement. */
  template <int W, int H, typename Shape>
  static void draw(ScanRef pipeline, Canvas &canvas,
                   const math::Vector &bounds_center, float bounds_radius,
                   const Shape &shape, FragmentShaderRef frag_fn, int max_steps,
                   float aa_width, const VolumeColumns<W> &columns) {
    draw_columns<W, H>(pipeline, canvas, bounds_center, bounds_radius, shape,
                       frag_fn, max_steps, aa_width, columns);
  }

private:
  /**
   * @brief Volume::draw from the shape's own placement, placed in FLASH.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam Shape Volume shape.
   * @param pipeline Plotting pipeline receiving the final colors.
   * @param canvas Destination canvas.
   * @param bounds_center Bounding sphere centre.
   * @param bounds_radius Bounding sphere radius.
   * @param shape Volume shape.
   * @param frag_fn Shader invoked once per shaded surface, up to twice per pixel.
   * @param max_steps Maximum sphere-tracing steps per ray.
   * @param aa_width Clearance at which coverage reaches zero.
   */
  template <int W, int H, typename Shape>
  HS_HOT_FLASH_MEMBER static void
  draw_fixed(PipelineRef pipeline, Canvas &canvas,
             const math::Vector &bounds_center, float bounds_radius,
             const Shape &shape, FragmentShaderRef frag_fn, int max_steps,
             float aa_width) {
    march<W, H, false>(pipeline, canvas, bounds_center, bounds_radius, shape,
                       frag_fn, max_steps, aa_width, nullptr);
  }

public:
  /**
   * @brief Volume::draw from per-column placements, with a shader that reads
   *        its column's sweep time.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam Shape Volume shape.
   * @param pipeline Plotting pipeline that leaves world positions unmoved.
   * @param canvas Destination canvas.
   * @param bounds_center Bounding sphere centre at the current endpoint.
   * @param bounds_radius Bounding sphere radius.
   * @param shape Volume shape at the current endpoint.
   * @param frag_fn Shader invoked once per shaded surface, up to twice per pixel,
   *        with the hit's local position and its column's sweep fraction.
   * @param max_steps Maximum sphere-tracing steps per ray.
   * @param aa_width Clearance at which coverage reaches zero.
   * @param columns Per-column placement.
   */
  template <int W, int H, typename Shape>
  static void draw(ScanRef pipeline, Canvas &canvas,
                   const math::Vector &bounds_center, float bounds_radius,
                   const Shape &shape, TimedShaderRef frag_fn, int max_steps,
                   float aa_width, const VolumeColumns<W> &columns) {
    draw_columns<W, H>(pipeline, canvas, bounds_center, bounds_radius, shape,
                       frag_fn, max_steps, aa_width, columns);
  }

  /**
   * @brief Volume::draw with per-column placements through a pipeline whose
   *        leading world stages move points (draw_pulled()).
   * @tparam W,H Canvas dimensions.
   * @tparam Shape Volume shape.
   * @tparam P Typed pipeline satisfying Scan::pulls_back_world.
   * @param pipeline Pipeline whose leading world stages move the volume.
   * @param canvas Destination canvas.
   * @param bounds_center Bounds centre at the current endpoint, unit length.
   * @param bounds_radius Bounds radius.
   * @param shape Volume shape.
   * @param frag_fn Shader invoked once per shaded surface, up to twice per pixel.
   * @param max_steps Sphere-tracing step limit.
   * @param aa_width Coverage band width.
   * @param columns The volume's placement per sweep fraction.
   */
  template <int W, int H, typename Shape, typename P>
    requires pulls_back_world<P>
  static void draw(P &pipeline, Canvas &canvas,
                   const math::Vector &bounds_center, float bounds_radius,
                   const Shape &shape, FragmentShaderRef frag_fn, int max_steps,
                   float aa_width, const VolumeColumns<W> &columns) {
    draw_pulled<W, H>(pipeline, canvas, bounds_center, bounds_radius, shape,
                      frag_fn, max_steps, aa_width, columns);
  }

  /**
   * @brief Volume::draw with a shader reading its column's sweep time and
   *        per-column placements, through a pipeline whose leading world
   *        stages move points (draw_pulled()).
   * @tparam W,H Canvas dimensions.
   * @tparam Shape Volume shape.
   * @tparam P Typed pipeline satisfying Scan::pulls_back_world.
   * @param pipeline Pipeline whose leading world stages move the volume.
   * @param canvas Destination canvas.
   * @param bounds_center Bounds centre at the current endpoint, unit length.
   * @param bounds_radius Bounds radius.
   * @param shape Volume shape.
   * @param frag_fn Shader invoked once per shaded surface, up to twice per pixel.
   * @param max_steps Sphere-tracing step limit.
   * @param aa_width Coverage band width.
   * @param columns The volume's placement per sweep fraction.
   */
  template <int W, int H, typename Shape, typename P>
    requires pulls_back_world<P>
  static void draw(P &pipeline, Canvas &canvas,
                   const math::Vector &bounds_center, float bounds_radius,
                   const Shape &shape, TimedShaderRef frag_fn, int max_steps,
                   float aa_width, const VolumeColumns<W> &columns) {
    draw_pulled<W, H>(pipeline, canvas, bounds_center, bounds_radius, shape,
                      frag_fn, max_steps, aa_width, columns);
  }

private:
  /**
   * @brief Volume::draw with per-column placements through a pipeline whose
   *        leading world stages move points, for either shader form.
   * @tparam W,H Canvas dimensions.
   * @tparam Shape Volume shape.
   * @tparam P Typed pipeline satisfying Scan::pulls_back_world.
   * @tparam ShaderFn FragmentShaderRef or TimedShaderRef.
   * @param pipeline Pipeline whose leading world stages move the volume.
   * @param canvas Destination canvas.
   * @param bounds_center Bounds centre at the current endpoint, unit length.
   * @param bounds_radius Bounds radius.
   * @param shape Volume shape.
   * @param frag_fn Shader invoked once per shaded surface, up to twice per pixel.
   * @param max_steps Sphere-tracing step limit.
   * @param aa_width Coverage band width.
   * @param columns The volume's placement per sweep fraction.
   * @details Each copy of rigid stages carries every column's placement
   * through the copy's poses at that column's sweep time; a stage with a
   * per-pixel inverse takes draw_mapped().
   */
  template <int W, int H, typename Shape, typename P, typename ShaderFn>
  static void
  draw_pulled(P &pipeline, Canvas &canvas, const math::Vector &bounds_center,
              float bounds_radius, const Shape &shape, ShaderFn frag_fn,
              int max_steps, float aa_width, const VolumeColumns<W> &columns) {
    if constexpr (pulls_back_per_pixel<P>) {
      draw_mapped<W, H>(pipeline, canvas, bounds_center, bounds_radius, shape,
                        frag_fn, max_steps, aa_width, columns);
    } else {
      for_each_pulled_copy<W, H>(
          pipeline, canvas, [&](ScanRef &ref, auto &chain) {
            const auto pull_column = [&](int c) {
              const math::Quaternion forward = chain.inverse_at(c).conjugate();
              const auto &from = columns.columns[c];
              auto to = from;
              to.center = math::rotate(from.center, forward);
              to.to_local.r0 = math::rotate(from.to_local.r0, forward);
              to.to_local.r1 = math::rotate(from.to_local.r1, forward);
              to.to_local.r2 = math::rotate(from.to_local.r2, forward);
              return to;
            };
            march<W, H, true>(ref, canvas, bounds_center, bounds_radius, shape,
                              frag_fn, max_steps, aa_width, &columns,
                              pull_column);
          });
    }
  }

  /**
   * @brief Volume::draw with per-column placements through a pipeline whose
   *        world stages include one with a per-pixel inverse.
   * @tparam W,H Canvas dimensions.
   * @tparam Shape Volume shape.
   * @tparam P Typed pipeline satisfying Scan::pulls_back_per_pixel.
   * @tparam ShaderFn FragmentShaderRef or TimedShaderRef.
   * @param pipeline Pipeline whose leading world stages move the volume.
   * @param canvas Destination canvas.
   * @param bounds_center Bounds centre at the current endpoint, unit length.
   * @param bounds_radius Bounds radius including the unscaled AA halo.
   * @param shape Volume shape.
   * @param frag_fn Shader invoked once per shaded surface, up to twice per pixel.
   * @param max_steps Sphere-tracing step limit.
   * @param aa_width Coverage band width on screen.
   * @param columns The volume's placement per sweep fraction.
   * @details Every pixel of the clip marches from its direction pulled back
   * through the stages at its column's sweep time, under that column's
   * placement. The coverage band is divided by the stages' stretch there, so
   * the edge keeps its width on screen. For shapes such as `SDF::WarpedVolume`,
   * the distance precision must cover @p aa_width divided by the smallest
   * stretch.
   */
  template <int W, int H, typename Shape, typename P, typename ShaderFn>
  HS_FLASH_MEMBER static void
  draw_mapped(P &pipeline, Canvas &canvas, const math::Vector &bounds_center,
              float bounds_radius, const Shape &shape, ShaderFn frag_fn,
              int max_steps, float aa_width, const VolumeColumns<W> &columns) {
    check_draw_arguments<W, H>(canvas, frag_fn, shape, bounds_center, aa_width);
    const auto shade = [&](int px, const math::Vector &local,
                           Fragment &frag) HS_HOT_INLINE {
      Spacetime::shade_at_column<W>(frag_fn, px, local, frag);
    };
    for_each_mapped_copy<W, H>(
        pipeline, canvas, nullptr, [&](auto &pixels, auto &tail) {
          auto emit = pixels.sink(tail);
          scan_mapped<W, H>(
              pixels, canvas,
              window_pieces<W>(canvas.clip().x_clip(), Spacetime::TimeWindow{}),
              [&](int px, int py, const math::Vector &p) {
                const float aa = aa_width / pixels.stretch();
                const float reach = bounds_radius + fmaxf(0.0f, aa - aa_width);
                math::Vector local_ro, local_vd;
                if (!prepare_volume_ray<W, true>(
                        p, shape, -bounds_center, -bounds_center,
                        &columns.at(px), reach * reach, 1.0f + reach, local_ro,
                        local_vd))
                  return;
                math::Vector closest_local;
                const float closest_d =
                    trace_closest(shape, local_ro, local_vd, reach, max_steps,
                                  aa, closest_local);
                if (closest_d >= aa)
                  return;
                composite_volume_sample(emit, canvas, px, py, shape, shade,
                                        closest_local, local_vd, reach, aa,
                                        closest_d);
              });
        });
  }

  /**
   * @brief Volume::draw from per-column placements.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam Shape Volume shape.
   * @tparam ShaderFn FragmentShaderRef, or TimedShaderRef, which also
   *         receives the hit's column sweep fraction.
   * @param pipeline Plotting pipeline that leaves world positions unmoved.
   * @param canvas Destination canvas.
   * @param bounds_center Bounding sphere centre at the current endpoint.
   * @param bounds_radius Bounding sphere radius.
   * @param shape Volume shape at the current endpoint.
   * @param frag_fn Shader invoked once per shaded surface, up to twice per pixel.
   * @param max_steps Maximum sphere-tracing steps per ray.
   * @param aa_width Clearance at which coverage reaches zero.
   * @param columns Per-column placement.
   */
  template <int W, int H, typename Shape, typename ShaderFn>
  HS_NOINLINE_NOCLONE static void
  draw_columns(ScanRef pipeline, Canvas &canvas,
               const math::Vector &bounds_center, float bounds_radius,
               const Shape &shape, ShaderFn frag_fn, int max_steps,
               float aa_width, const VolumeColumns<W> &columns) {
    march<W, H, true>(pipeline, canvas, bounds_center, bounds_radius, shape,
                      frag_fn, max_steps, aa_width, &columns);
  }

  /** @brief Shades the nearest volume sample and its occluded AA background.
   * @param pipeline Destination plotting pipeline.
   * @param canvas Destination canvas.
   * @param px Pixel column.
   * @param py Pixel row.
   * @param shape Local-space volume shape.
   * @param shade Fragment shader.
   * @param closest_local Nearest sampled local position.
   * @param local_vd Unit local ray direction.
   * @param bounds_radius Bounding radius.
   * @param aa_width AA clearance width.
   * @param closest_d Nearest sampled clearance. */
  template <typename PipelineT, typename Shape, typename Shade>
  HS_HOT_INLINE static void
  composite_volume_sample(PipelineT pipeline, Canvas &canvas, int px, int py,
                          const Shape &shape, Shade &&shade,
                          const math::Vector &closest_local,
                          const math::Vector &local_vd, float bounds_radius,
                          float aa_width, float closest_d) {
    Fragment frag;
    frag.pos = closest_local;
    frag.size = closest_d;
    shade(px, closest_local, frag);

    // One-sided AA with quintic kernel
    float hit_threshold = aa_width * SOLID_FRACTION;
    float edge_alpha;

    if (closest_d <= hit_threshold) {
      // FAST PATH: Solid hit. No probe needed.
      edge_alpha = 1.0f;
    } else {
      // SLOW PATH: fuzzy AA border. Standard one-sided AA coverage...
      edge_alpha = volume_edge_coverage(closest_d, hit_threshold, aa_width);

      // ...then probe behind the halo for a surface this edge occludes.
      Occluder occ =
          probe_occluder(shape, closest_local, local_vd, bounds_radius,
                         hit_threshold, aa_width, closest_d);
      const float bg_coverage = occ.solid ? 1.0f : occ.soft;
      if (bg_coverage > MIN_ALPHA) {
        Fragment bg;
        bg.pos = occ.behind;
        bg.size = occ.distance;
        shade(px, occ.behind, bg);
        if (bg.color.alpha * bg_coverage > MIN_ALPHA) {
          HS_PROFILE_DEEP(vol_plot);
          pipeline.plot(canvas, px, py, bg.color.color, 0.0f,
                        bg.color.alpha * bg_coverage);
        }
      }
    }

    if (frag.color.alpha * edge_alpha > MIN_ALPHA) {
      HS_PROFILE_DEEP(vol_plot);
      pipeline.plot(canvas, px, py, frag.color.color, 0.0f,
                    frag.color.alpha * edge_alpha);
    }
  }

  /** @brief Culls the world-space ray and transforms its origin into the volume.
   * @param p World pixel position.
   * @param shape Local-space volume shape.
   * @param ray Fixed world ray direction.
   * @param ray_local Fixed local ray direction.
   * @param column Placement of this pixel's column, read only with COLUMNS.
   * @param bounds_r2 Squared bounding radius.
   * @param start_offset Ray start offset.
   * @param local_ro Receives the local ray origin.
   * @param local_vd Receives the local ray direction.
   * @return Whether the ray can reach the volume. */
  template <int W, bool COLUMNS, typename Shape>
  HS_HOT_INLINE static bool
  prepare_volume_ray(const math::Vector &p, const Shape &shape,
                     const math::Vector &ray, const math::Vector &ray_local,
                     const typename VolumeColumns<W>::Column *column,
                     float bounds_r2, float start_offset,
                     math::Vector &local_ro, math::Vector &local_vd) {
    math::Vector vd = ray;
    local_vd = ray_local;
    if constexpr (COLUMNS) {
      vd = -column->center;
      local_vd = column->local_vd;
    }
    // Back-face cull
    float facing = p.x * vd.x + p.y * vd.y + p.z * vd.z;
    if (facing >= 0.0f)
      return false;

    // Orthographic ray-sphere cull
    float pp_x = p.x - facing * vd.x;
    float pp_y = p.y - facing * vd.y;
    float pp_z = p.z - facing * vd.z;
    if (pp_x * pp_x + pp_y * pp_y + pp_z * pp_z > bounds_r2)
      return false;

    // Orthographic ray origin: outside the unit sphere
    math::Vector ro(pp_x - vd.x * start_offset, pp_y - vd.y * start_offset,
                    pp_z - vd.z * start_offset);

    // The local ray direction is constant per placement.
    if constexpr (COLUMNS)
      local_ro = column->to_local.apply(ro - column->center);
    else
      local_ro = shape.origin_to_local(ro);
    return true;
  }

  /** @brief Validates arguments shared by the volume draw paths.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam Shape Volume shape.
   * @tparam ShaderFn Fragment shader type.
   * @param canvas Destination canvas.
   * @param frag_fn Fragment shader.
   * @param shape Volume shape.
   * @param bounds_center Bounding sphere center.
   * @param aa_width Positive clearance at which coverage reaches zero. */
  template <int W, int H, typename Shape, typename ShaderFn>
  HS_HOT_INLINE static void
  check_draw_arguments(const Canvas &canvas, const ShaderFn &frag_fn,
                       const Shape &shape, const math::Vector &bounds_center,
                       float aa_width) {
    check_canvas_dims<W, H>(canvas);
    check_fragment_shader(frag_fn);
    if constexpr (requires { shape.check_trace_preconditions(); })
      shape.check_trace_preconditions();
    HS_CHECK(fabsf(math::dot(bounds_center, bounds_center) - 1.0f) <
                 math::TOLERANCE,
             "Scan::Volume: bounds_center must be unit length");
    HS_CHECK(aa_width > 0.0f, "Scan::Volume: aa_width must be positive");
  }

  /**
   * @brief Marching body shared by the fixed and per-column draws.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam COLUMNS Whether @p columns places each column.
   * @tparam Shape Volume shape.
   * @tparam ShaderFn Erased shader form; a TimedShaderRef runs only with
   *         COLUMNS.
   * @tparam PlaceFn Callable mapping a sweep index to a pulled placement, or
   *         std::nullptr_t for the fixed and untransformed paths.
   * @param pipeline Plotting pipeline receiving the final colors.
   * @param canvas Destination canvas.
   * @param bounds_center Bounding sphere centre.
   * @param bounds_radius Bounding sphere radius.
   * @param shape Volume shape.
   * @param frag_fn Shader invoked once per shaded surface, up to twice per pixel.
   * @param max_steps Maximum sphere-tracing steps per ray.
   * @param aa_width Clearance at which coverage reaches zero.
   * @param columns Installed placements when COLUMNS and no pull is needed.
   * @param pull_column Transforms one placement for a pulled-back copy.
   */
  template <int W, int H, bool COLUMNS, typename Shape, typename ShaderFn,
            typename PlaceFn = std::nullptr_t>
  HS_HOT_INLINE static void
  march(std::conditional_t<COLUMNS, ScanRef, PipelineRef> pipeline,
        Canvas &canvas, const math::Vector &bounds_center, float bounds_radius,
        const Shape &shape, ShaderFn frag_fn, int max_steps, float aa_width,
        const VolumeColumns<W> *columns, PlaceFn pull_column = nullptr) {
    check_draw_arguments<W, H>(canvas, frag_fn, shape, bounds_center, aa_width);

    const math::Vector ray = -bounds_center;

    // Ray must start behind the farthest extent of the shape.
    float start_offset = 1.0f + bounds_radius;

    float bounds_r2 = bounds_radius * bounds_radius;

    // Scalar ray progress requires a unit local direction and origin-centered
    // bounds. Fixed draws share `ray_local` across pixels. Column draws use
    // each column's `local_vd`.
    auto [local_bc, ray_local] = shape.ray_to_local(bounds_center, ray);
    HS_CHECK(fabsf(math::dot(ray_local, ray_local) - 1.0f) < math::TOLERANCE,
             "Scan::Volume: ray_to_local must preserve length");
    HS_CHECK(math::dot(local_bc, local_bc) < math::TOLERANCE,
             "Scan::Volume: bounds_center must map to the shape's origin");

    const auto &cr = source_clip<W, H>(pipeline, canvas);

    const auto shade = [&](int px, const math::Vector &local,
                           Fragment &frag) HS_HOT_INLINE {
      HS_PROFILE_DEEP(vol_shade);
      if constexpr (COLUMNS)
        Spacetime::shade_at_column<W>(frag_fn, px, local, frag);
      else
        frag_fn(local, frag);
    };
    const auto march_pixel =
        [&](int px, int py, const math::Vector &p,
            const typename VolumeColumns<W>::Column *column) HS_HOT_INLINE {
          math::Vector local_ro, local_vd;
          if (!prepare_volume_ray<W, COLUMNS>(p, shape, ray, ray_local, column,
                                              bounds_r2, start_offset, local_ro,
                                              local_vd))
            return 1;
          math::Vector closest_local;

          // --- Sphere tracing in local space ---
          float closest_d =
              trace_closest(shape, local_ro, local_vd, bounds_radius, max_steps,
                            aa_width, closest_local);

          // trace_closest's report upper-bounds the ray's clearance, so it
          // cannot vouch for a pole-LOD block.
          if (closest_d >= aa_width)
            return 1;

          composite_volume_sample(pipeline, canvas, px, py, shape, shade,
                                  closest_local, local_vd, bounds_radius,
                                  aa_width, closest_d);
          return 1;
        };
    if constexpr (!std::is_same_v<PlaceFn, std::nullptr_t>) {
      static_assert(COLUMNS);
      math::TrigLUT<W, H>::ensure();
      const float arc = asinf(fminf(bounds_radius, 1.0f));
      const float *ct = math::TrigLUT<W, H>::cos_theta_data();
      const float *st = math::TrigLUT<W, H>::sin_theta.data();
      walk_clip_column_times<W>(cr.x_clip(), [&](int c, bool near, bool far) {
        const auto column = pull_column(c);
        const float phi = acosf(hs::clamp(column.center.y, -1.0f, 1.0f));
        const auto bounds = SDF::phi_bounds_to_rows<H>(phi - arc, phi + arc);
        int y_lo, y_hi;
        if (!clamp_rows_to_clip(bounds, cr, y_lo, y_hi))
          return;
        for (int arm = 0; arm < 2; ++arm) {
          if (!(arm ? far : near))
            continue;
          const int x = c + arm * (W / 2);
          for (int y = y_lo; y <= y_hi; ++y) {
            const float sp = math::TrigLUT<W, H>::sin_phi[y];
            const float cp = math::TrigLUT<W, H>::cos_phi[y];
            march_pixel(x, y, {sp * ct[x], cp, sp * st[x]}, &column);
          }
        }
      });
    } else {
      float cap_radius = bounds_radius;
      if constexpr (COLUMNS)
        cap_radius = columns->cap_radius(bounds_center, bounds_radius);
      BoundingSphere<W, H> bounds(bounds_center, cap_radius);
      const bool full_sweep = COLUMNS && cap_radius == 1.0f;
      if (full_sweep) {
        bounds.y_min = 0;
        bounds.y_max = H - 1;
      }
      int vol_y_lo, vol_y_hi;
      if (!clamp_rows_to_clip(bounds, cr, vol_y_lo, vol_y_hi))
        return;

      if constexpr (COLUMNS)
        scan_region<W, H>(
            vol_y_lo, vol_y_hi,
            [&](int y, auto &&out) {
              if (full_sweep) {
                out(0.0f, float(W));
                return true;
              }
              return bounds.get_intervals(y, out);
            },
            [&](int px, int py, const math::Vector &p, int) {
              return march_pixel(px, py, p, &columns->at(px));
            },
            cr.x_clip());
      else
        scan_region_flash<W, H, false>(
            vol_y_lo, vol_y_hi,
            [&](int y, auto &&out)
                HS_HOT_INLINE { return bounds.get_intervals(y, out); },
            [&](int px, int py, const math::Vector &p, int)
                HS_HOT_INLINE { return march_pixel(px, py, p, nullptr); },
            cr.x_clip(), nullptr);
    }
  }
};
HS_O3_END

} // namespace Scan
