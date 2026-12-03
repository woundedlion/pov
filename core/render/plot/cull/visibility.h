/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "core/render/plot/cull/region.h"
#include "core/render/plot/cull/samplers.h"
#include "core/render/plot/cull/spans.h"
#include "core/render/plot/cull/pipeline.h"

/** @file visibility.h
 * @brief Clip-visibility gates for dots, caps, rings and trails, and the
 * pipeline-aware screen step.
 */

namespace Plot {

/** @brief A wrapped knot interval intersecting a spherical cap. */
struct KnotArc {
  int first;  ///< First knot, wrapped into the ring.
  int count;  ///< Number of consecutive knots.
  bool empty; ///< Whether the cap excludes the ring.
};

/** @brief Conservatively bounds a cap's footprint on a ring.
 * @param cos_t,sin_t Ring colatitude cosine and sine.
 * @param axial Cap centre projected onto the ring axis.
 * @param radial Cap centre's radial projection length.
 * @param azimuth Cap centre's azimuth in radians.
 * @param cos_radius Cosine of the cap radius.
 * @param n Number of ring knots.
 * @param margin Cosine-space numerical padding.
 * @return Padded wrapped interval of knots that can intersect the cap. */
HS_HOT_INLINE inline KnotArc cap_ring_arc(float cos_t, float sin_t, float axial,
                                          float radial, float azimuth,
                                          float cos_radius, int n,
                                          float margin) {
  const float a_term = cos_t * axial;
  const float b_term = sin_t * radial;
  int first = 0;
  int count = n;
  if (b_term > margin) {
    const float q = (cos_radius - margin - a_term) / b_term;
    if (q >= 1.0f)
      return {0, 0, true};
    if (q > -1.0f) {
      const float cells_per_radian = n / (2.0f * math::PI_F);
      const float half = acosf(q) * cells_per_radian;
      const float center = azimuth * cells_per_radian;
      first = static_cast<int>(floorf(center - half)) - 1;
      count = static_cast<int>(ceilf(center + half)) + 1 - first + 1;
      if (count > n)
        count = n;
      first = first % n;
      if (first < 0)
        first += n;
    }
  }
  return {first, count, false};
}

/** @brief Tests a transformed geodesic against a motion-padded region.
 * @tparam W,H Canvas dimensions.
 * @param region Exact clip and angular motion bound.
 * @param a,b Transformed endpoint geometry.
 * @return Whether the edge reaches the region. */
template <int W, int H>
HS_HOT_FLASH_MEMBER bool geodesic_reaches_region(const CullRegion &region,
                                                 const math::Vector &a,
                                                 const math::Vector &b) {
  const auto span = make_geodesic_edge_span(a, b);
  float lo, hi;
  geodesic_row_span_rows<H>(y_to_screen_row<H>(a.y), y_to_screen_row<H>(b.y), a,
                            b, span, lo, hi);
  if (!region.could_intersect_rows<H>(lo, hi + GEODESIC_ROW_AA_PAD))
    return false;
  if (!region.x_clip().active)
    return true;
  int start, length;
  if (!geodesic_col_span<W>(a, b, span, start, length))
    return true;
  return region.arc_reaches_columns<W>(start, length,
                                       region.column_pad_rows<W, H>(lo, hi));
}

/** @brief Culls an endpoint geodesic against its motion-padded region.
 * @tparam W,H Canvas dimensions.
 * @param pipeline Pipeline forwarding endpoint geometry.
 * @param region Exact clip and angular motion bound.
 * @param a,b Endpoint geometry at t = 1.
 * @return Whether the swept edge can reach the clip. */
template <int W, int H, typename PipelineT>
HS_HOT_INLINE inline bool
edge_visible_in_region(PipelineT &pipeline, const CullRegion &region,
                       const math::Vector &a, const math::Vector &b) {
  auto pred = [&](const math::Vector &ea, const math::Vector &eb,
                  const math::Basis *) HS_HOT_INLINE {
    return geodesic_reaches_region<W, H>(region, ea, eb);
  };
  return pipeline_could_intersect_clip(pipeline, a, b, nullptr, pred);
}

/**
 * @brief True when AntiAlias would emit any tap of a projected dot in @p cr.
 * @tparam W,H Rasterization resolution (pixel grid).
 * @param cr Active clip region.
 * @param xc Precomputed x-clip predicate for @p cr.
 * @param row Precomputed projected row.
 * @param col Precomputed projected column; its fractional part sets tap
 * weights. A zero fractional part is conservative when x clipping is inactive.
 * @details Tests the taps Screen::AntiAlias would emit, sharing splat_taps and
 * SPLAT_TAP_CUTOFF with it. The gate runs before shading, so it tests tap
 * geometry only.
 * @return Whether any tap lands in @p cr.
 */
template <int W, int H>
static inline bool antialiased_dot_visible_in_clip(const ClipRegion &cr,
                                                   const ClipRegion::XClip &xc,
                                                   float row, float col) {
  const int y0 = static_cast<int>(floorf(row));
  const int y1 = y0 + 1;
  const bool y0_ok = y0 >= 0 && y0 < H;
  const bool y1_ok = y1 >= 0 && y1 < H;
  if ((!y0_ok || !cr.contains_y(y0)) && (!y1_ok || !cr.contains_y(y1)))
    return false;

  const Filter::Screen::SplatTaps t =
      Filter::Screen::splat_taps<W, H>(col, row);
  auto visible = [&](int x, int y, float weight) {
    return weight > Filter::Screen::SPLAT_TAP_CUTOFF && cr.contains_y(y) &&
           !xc.clipped(x);
  };
  return (t.y0_physical &&
          (visible(t.x0, t.y0, t.v00) || visible(t.x1, t.y0, t.v10))) ||
         (t.y1_physical &&
          (visible(t.x0, t.y1, t.v01) || visible(t.x1, t.y1, t.v11)));
}

/**
 * @brief World up axis, in object space, of every rigid world-stage copy.
 * @details screen_step reads only the y-components of the rotated position,
 * tangent and their cross product; for rotation R each equals a dot product of
 * the unrotated vector with Rᵀŷ. The copies' rotations do not depend on the
 * rasterized geometry.
 */
struct ScreenStepAxes {
  static constexpr int CAPACITY = 16;    ///< Most copies the table holds.
  std::array<math::Vector, CAPACITY> up; /**< Rᵀŷ per copy. */
  int count = 0;                         /**< Live entries in up. */
  bool nonrigid = false; /**< A stage cannot report its copies. */
  bool overflow =
      false; /**< More copies than CAPACITY, or a stage forwarded a copy without its basis. */

  /** @brief True when the table replaces the per-sample stage walk.
   *  @return Whether the table is usable. */
  bool usable() const { return !overflow; }
};

/**
 * @brief Minimum screen step over every world-stage copy, from their up axes.
 * @param sample Unrotated sample position and tangent.
 * @param axes Usable table from screen_step_axes().
 * @return The step pipeline_screen_step would return for @p sample.
 */
template <int W, int H>
HS_HOT_INLINE inline float screen_step_from_axes(const SamplePT &sample,
                                                 const ScreenStepAxes &axes) {
  constexpr float BASE_STEP = math::RADIANS_PER_COLUMN<W>;
  if (math::dot(sample.tan, sample.tan) < math::EPS_NORMALIZE_SQ)
    return BASE_STEP;
  if (axes.nonrigid)
    return BASE_STEP * MIN_POLE_SCALE;
  const math::Vector n = math::cross(sample.pos, sample.tan);
  float step = BASE_STEP;
  for (int k = 0; k < axes.count; ++k) {
    const math::Vector &u = axes.up[k];
    step = fminf(step, screen_step_components<W, H>(
                           math::dot(sample.pos, u), math::dot(sample.tan, u),
                           -math::dot(n, u), BASE_STEP));
  }
  return step;
}

/**
 * @brief Collects each world-stage copy's up axis by sending the identity basis
 * through the pipeline's still-sampling poses.
 * @param pipeline Pipeline whose world stages are walked.
 * @return The per-copy axes; `overflow` marks a table usable() rejects,
 *         `nonrigid` one that yields the pole-floor step.
 */
template <typename PipelineT>
HS_HOT_FLASH_MEMBER ScreenStepAxes screen_step_axes(PipelineT &pipeline) {
  ScreenStepAxes axes;
  const math::Basis IDENTITY{math::X_AXIS, math::Y_AXIS, math::Z_AXIS};
  axes.nonrigid = pipeline_sampling_edge(
      pipeline, math::X_AXIS, math::Y_AXIS, &IDENTITY,
      [&](const math::Vector &, const math::Vector &, const math::Basis *rb) {
        if (!rb || axes.count == ScreenStepAxes::CAPACITY) {
          axes.overflow = true;
          return false;
        }
        axes.up[axes.count++] = math::Vector(rb->u.y, rb->v.y, rb->w.y);
        return false;
      });
  return axes;
}

/**
 * @brief Screen step at the rendered latitude of every world-stage copy.
 * @tparam W Rasterization width (pixel grid).
 * @tparam H Rasterization height (pixel grid).
 * @tparam PipelineT Render pipeline type.
 * @param pipeline Pipeline whose world stages are walked.
 * @param sample Unrotated sample position and tangent.
 * @param world_identity True when the world stages leave the sample unmoved.
 * @param axes Optional table from screen_step_axes(); used when usable().
 * @return Minimum arc-length step over the copies, in radians.
 */
template <int W, int H, typename PipelineT>
HS_HOT_FLASH_MEMBER float
pipeline_screen_step(PipelineT &pipeline, const SamplePT &sample,
                     bool world_identity,
                     const ScreenStepAxes *axes = nullptr) {
  constexpr float BASE_STEP = math::RADIANS_PER_COLUMN<W>;
  if (world_identity) {
    return screen_step<W, H>(sample.pos, sample.tan, BASE_STEP);
  }
  if (math::dot(sample.tan, sample.tan) < math::EPS_NORMALIZE_SQ)
    return BASE_STEP;
  float step = BASE_STEP;
  if (axes && axes->usable())
    return screen_step_from_axes<W, H>(sample, *axes);
  // False visits every still-sampling pose.
  const bool nonrigid = pipeline_sampling_edge(
      pipeline, sample.pos, sample.tan, nullptr,
      [&](const math::Vector &pos, const math::Vector &tan, const math::Basis *)
          HS_HOT_FLASH_MEMBER {
            step = fminf(step, screen_step<W, H>(pos, tan, BASE_STEP));
            return false;
          });
  return nonrigid ? BASE_STEP * MIN_POLE_SCALE : step;
}

/**
 * @brief Clip visibility of one polyline edge, routed through the
 *        pipeline's world stages.
 * @tparam W,H Rasterization resolution (pixel grid).
 * @tparam PipelineT Pipeline type.
 * @param pipeline Render pipeline; world stages re-emit the edge under their
 *        plot-time rotations before the span test.
 * @param cr Active clip region.
 * @param xc Precomputed x-clip predicate for @p cr.
 * @param a Edge start (unit sphere point).
 * @param b Edge end (unit sphere point).
 * @param pb Planar projection basis for the edge, or null for geodesic.
 * @return True if the rendered edge could produce a pixel inside the clip.
 */
template <int W, int H, typename PipelineT>
static inline bool
edge_visible_in_clip(PipelineT &pipeline, const ClipRegion &cr,
                     const ClipRegion::XClip &xc, const math::Vector &a,
                     const math::Vector &b, const math::Basis *pb) {
  const float motion = [&]() HS_HOT_INLINE {
    if constexpr (requires { pipeline.sweep_arc(); })
      return pipeline.sweep_arc();
    else
      return 0.0f;
  }();
  auto pred = [&](const math::Vector &ea, const math::Vector &eb,
                  const math::Basis *bp) HS_FLASH_INLINE {
    if (motion > 0.0f) {
      const CullRegion region(cr, xc, motion);
      if (!bp)
        return geodesic_reaches_region<W, H>(region, ea, eb);
      const PlanarEdgeSpan span = make_planar_edge_span(ea, eb, *bp);
      return planar_span_reaches_clip<W, H>(
          ea, eb, *bp, span, xc.active,
          [&](float lo, float hi) {
            return region.could_intersect_rows<H>(lo, hi);
          },
          [&](int start, int length, float lo, float hi) {
            return region.arc_reaches_columns<W>(
                start, length, region.column_pad_rows<W, H>(lo, hi));
          });
    }
    if (bp == nullptr) {
      // Geodesic: both span bounds share one edge setup (angle, arc pole).
      const GeodesicEdgeSpan es = make_geodesic_edge_span(ea, eb);
      return exact_geodesic_edge_visible<W, H>(
          cr, xc, y_to_screen_row<H>(ea.y), y_to_screen_row<H>(eb.y), ea, eb,
          es, [&](int &col_s, int &col_len) {
            return geodesic_col_span<W>(ea, eb, es, col_s, col_len);
          });
    }
    // Planar: both span bounds share one projection + chart-line sample set.
    const PlanarEdgeSpan ps = make_planar_edge_span(ea, eb, *bp);
    return planar_edge_visible_in_clip<W, H>(cr, xc, ea, eb, *bp, ps);
  };
  return pipeline_could_intersect_clip(pipeline, a, b, pb, pred);
}

/**
 * @brief Clip visibility from a precomputed geodesic edge span.
 * @tparam W,H Rasterization resolution (pixel grid).
 * @tparam PipelineT Pipeline type with no world cull stage.
 * @param pipeline Render pipeline.
 * @param cr Active clip region.
 * @param xc Precomputed x-clip predicate for @p cr.
 * @param a Edge start (unit sphere point).
 * @param b Edge end (unit sphere point).
 * @param es Shared setup from make_geodesic_edge_span(a, b).
 * @return True if the rendered edge could produce a pixel inside the clip.
 */
template <int W, int H, typename PipelineT>
static inline bool
edge_visible_in_clip(PipelineT &pipeline, const ClipRegion &cr,
                     const ClipRegion::XClip &xc, const math::Vector &a,
                     const math::Vector &b, const GeodesicEdgeSpan &es) {
  static_assert(pipeline_hoistable_cull<PipelineT>(),
                "a precomputed geodesic span requires a hoistable cull");
  auto pred = [&](const math::Vector &ea, const math::Vector &eb,
                  const math::Basis *) {
    return exact_geodesic_edge_visible<W, H>(
        cr, xc, y_to_screen_row<H>(ea.y), y_to_screen_row<H>(eb.y), ea, eb, es,
        [&](int &col_s, int &col_len) {
          return geodesic_col_span<W>(ea, eb, es, col_s, col_len);
        });
  };
  return pipeline_could_intersect_clip(pipeline, a, b, nullptr, pred);
}

/** @brief Cap center and longitude wedge precomputed for a fixed clip. */
struct CapCenter {
  float beta;     /**< Center colatitude, radians. */
  float sin_beta; /**< Sine of beta when columns_active. */
  float
      column_distance; /**< Wrapped distance to the clip longitude, radians. */
  float column_half_width; /**< Conservative clip half-width, radians. */
  bool columns_active;     /**< The clip restricts longitude. */
};

/** @brief Angular slack for fast_acos, radians. */
inline constexpr float CAP_ACOS_PAD =
    static_cast<float>(10.0 * math::FAST_ACOS_MAX_ERROR);
/** @brief Angular slack for fast_atan2, radians. */
inline constexpr float CAP_ATAN2_PAD =
    static_cast<float>(math::FAST_ATAN2_MAX_ERROR);

/** @brief Longitude bounds shared by caps tested against one clip or
 *         window. */
struct CapColumns {
  float longitude;  /**< Midpoint longitude, radians. */
  float half_width; /**< Conservative longitude half-width, radians. */
  bool active;      /**< Whether the bounds restrict longitude. */
  float period;     /**< Longitude period of the bounds, radians. */
};

/**
 * @brief Precomputes a clip's longitude bounds.
 * @param cr Render clip.
 * @return Longitude bounds reusable for every cap center.
 */
HS_HOT_INLINE inline CapColumns cap_columns(const ClipRegion &cr) {
  const ClipRegion::XClip xc = cr.x_clip();
  if (!xc.active)
    return {0, 0, false, math::TWO_PI_F};
  const ColumnBand columns = ColumnBand::of(xc);
  const CentreHalf band = columns.centre_half(cr.w, columns.cap_half(cr.w));
  return {band.centre, band.half, true, math::TWO_PI_F};
}

/**
 * @brief A render-x window's longitude bounds, folded onto half a turn.
 * @tparam W Even canvas width.
 * @param window Render-x window.
 * @return Bounds of the window's two runs, which lie half a turn apart.
 */
template <int W>
HS_HOT_INLINE inline CapColumns
cap_window_columns(const Spacetime::TimeWindow &window) {
  constexpr float COLUMN = math::TWO_PI_F / W;
  const float count = static_cast<float>(window.end - window.begin);
  return {(static_cast<float>(window.begin) + count * 0.5f - 0.5f) * COLUMN,
          (count * 0.5f + 1.5f) * COLUMN, window.active, math::PI_F};
}

/**
 * @brief Precomputes the longitude wedge for a cap and clip.
 * @param columns Hoisted clip longitude bounds.
 * @param dir Unit cap center direction.
 * @param beta Center colatitude, radians.
 * @return Cap center with longitude bounds when the clip restricts columns.
 */
HS_HOT_INLINE inline CapCenter cap_column_center(const CapColumns &columns,
                                                 const math::Vector &dir,
                                                 float beta) {
  CapCenter center{beta, 0, 0, 0, columns.active};
  if (!columns.active)
    return center;
  const float y = hs::clamp(dir.y, -1.0f, 1.0f);
  center.sin_beta = sqrtf(1.0f - y * y);
  center.column_half_width = columns.half_width;
  const float longitude = math::fast_atan2(dir.z, dir.x);
  center.column_distance =
      fabsf(math::wrap_t((longitude - columns.longitude) / columns.period +
                         0.5f) -
            0.5f) *
      columns.period;
  return center;
}

/**
 * @brief Derives a cap's longitude wedge from a render clip.
 * @param cr Render clip.
 * @param dir Unit cap center direction.
 * @param beta Center colatitude, radians.
 * @return Cap center with longitude bounds.
 */
inline CapCenter cap_column_center(const ClipRegion &cr,
                                   const math::Vector &dir, float beta) {
  return cap_column_center(cap_columns(cr), dir, beta);
}

/**
 * @brief Hoists a cap center's angles and column wedge for one clip.
 * @param cr Clip region.
 * @param dir Unit cap center direction.
 * @return Center data reusable against the same clip.
 */
inline CapCenter make_cap_center(const ClipRegion &cr,
                                 const math::Vector &dir) {
  return cap_column_center(cr, dir,
                           math::fast_acos(hs::clamp(dir.y, -1.0f, 1.0f)));
}

/**
 * @brief Rejects a cap outside the clip rows before testing its columns.
 * @tparam H Canvas height.
 * @param cr Clip region.
 * @param beta Cap center colatitude, radians.
 * @param half_angle Cap radius including stroke/AA pad, radians.
 * @param columns Callback receiving the radius clamped to PI.
 * @return False for disjoint rows, otherwise the column callback result.
 */
template <int H, typename ColumnTest>
HS_HOT_INLINE inline bool cap_may_touch_clip_rows(const ClipRegion &cr,
                                                  float beta, float half_angle,
                                                  ColumnTest &&columns) {
  const float t2 = fminf(half_angle, math::PI_F);
  const float phi_lo = fmaxf(beta - t2 - CAP_ACOS_PAD, 0.0f);
  const float phi_hi = fminf(beta + t2 + CAP_ACOS_PAD, math::PI_F);
  if (!cr.could_intersect_y(math::phi_to_y<H>(phi_lo),
                            math::phi_to_y<H>(phi_hi)))
    return false;
  return columns(t2);
}

/** @brief Whether a padded cap reaches either pole.
 * @param beta Center colatitude, radians.
 * @param half_angle Cap radius clamped to PI, radians.
 * @return Whether the cap includes the north or south pole. */
HS_HOT_INLINE inline bool cap_reaches_pole(float beta, float half_angle) {
  return beta <= half_angle + CAP_ACOS_PAD ||
         math::PI_F - beta <= half_angle + CAP_ACOS_PAD;
}

/** @brief Longitude half-width of a cap that excludes both poles.
 * @param sin_half_angle Sine of the cap's angular radius.
 * @param sin_beta Sine of the center's colatitude.
 * @return Longitude half-width, radians. */
HS_HOT_INLINE inline float cap_longitude_half_width(float sin_half_angle,
                                                    float sin_beta) {
  return math::PI_F / 2.0f -
         math::fast_acos(hs::clamp(sin_half_angle / sin_beta, 0.0f, 1.0f));
}

/**
 * @brief Conservatively tests a cap against its precomputed longitude wedge.
 * @param center Data derived from the same clip and cap center.
 * @param t2 Cap radius clamped to PI, radians.
 * @param sin_half_angle sinf(t2).
 * @return False only when the cap misses the clip columns.
 */
inline bool cap_may_touch_clip_columns(const CapCenter &center, float t2,
                                       float sin_half_angle) {
  if (!center.columns_active || cap_reaches_pole(center.beta, t2))
    return true;
  const float dlam = cap_longitude_half_width(sin_half_angle, center.sin_beta);
  return center.column_distance <=
         dlam + center.column_half_width + CAP_ACOS_PAD + CAP_ATAN2_PAD;
}

/**
 * @brief Tests a cap using a center hoisted against the same clip.
 * @tparam H Canvas height.
 * @param cr Clip used to compute center.
 * @param center Hoisted cap center.
 * @param half_angle Cap radius including stroke/AA pad, radians.
 * @param sin_half_angle sinf(min(half_angle, PI)).
 * @return False only when the cap misses the clip.
 */
template <int H>
inline bool cap_may_touch_clip(const ClipRegion &cr, const CapCenter &center,
                               float half_angle, float sin_half_angle) {
  return cap_may_touch_clip_rows<H>(cr, center.beta, half_angle, [&](float t2) {
    return cap_may_touch_clip_columns(center, t2, sin_half_angle);
  });
}

/**
 * @brief Conservatively tests a cap against longitude bounds, deriving its
 *        wedge only when it can miss them.
 * @param columns Longitude bounds.
 * @param dir Unit cap center direction.
 * @param beta Center colatitude, radians.
 * @param t2 Cap radius clamped to PI, radians.
 * @param sin_half_angle sinf(t2).
 * @return False only when the cap misses the bounds.
 */
HS_HOT_INLINE inline bool cap_may_touch_columns(const CapColumns &columns,
                                                const math::Vector &dir,
                                                float beta, float t2,
                                                float sin_half_angle) {
  if (!columns.active || cap_reaches_pole(beta, t2))
    return true;
  return cap_may_touch_clip_columns(cap_column_center(columns, dir, beta), t2,
                                    sin_half_angle);
}

/** @brief A render clip and its longitude bounds, shared by the caps tested
 *         against it. */
struct CapClip {
  const ClipRegion &clip; /**< Render clip whose lifetime covers the tests. */
  CapColumns columns;     /**< The clip's longitude bounds. */

  /** @brief Hoists a clip's longitude bounds.
   * @param cr Render clip.
   * @return The clip with its bounds. */
  HS_HOT_INLINE static CapClip of(const ClipRegion &cr) {
    return {cr, cap_columns(cr)};
  }
};

/** @brief A cap to test against a CapClip: its center, angular radius and
 *         the sine of its radius. */
struct CapQuery {
  math::Vector dir;     /**< Unit center; read only when not hoisted. */
  CapCenter center;     /**< Center colatitude, and the longitude wedge when
                           hoisted. */
  float half_angle;     /**< Radius including stroke/AA pad, radians. */
  float sin_half_angle; /**< sinf(min(half_angle, PI)). */
  bool hoisted;         /**< The wedge was derived against the tested clip. */

  /** @brief A cap about a direction; the test derives its wedge.
   * @param dir Unit cap center direction.
   * @param half_angle Cap angular radius including stroke/AA pad, radians.
   * @param sin_half_angle sinf(min(half_angle, PI)).
   * @return The query. */
  HS_HOT_INLINE static CapQuery at(const math::Vector &dir, float half_angle,
                                   float sin_half_angle) {
    return {dir,
            {math::fast_acos(hs::clamp(dir.y, -1.0f, 1.0f)), 0, 0, 0, false},
            half_angle,
            sin_half_angle,
            false};
  }

  /** @brief A cap about a center hoisted against the tested clip.
   * @param center Center from make_cap_center() on the same clip.
   * @param half_angle Cap angular radius including stroke/AA pad, radians.
   * @param sin_half_angle sinf(min(half_angle, PI)).
   * @return The query. */
  HS_HOT_INLINE static CapQuery at(const CapCenter &center, float half_angle,
                                   float sin_half_angle) {
    return {{}, center, half_angle, sin_half_angle, true};
  }
};

/**
 * @brief Conservative test: can a spherical cap reach a clip's render region?
 * @tparam H Canvas height in rows.
 * @param cap Clip and its longitude bounds.
 * @param query The cap.
 * @return False only when no fragment inside the cap can land in the clip's
 * render region; true is always safe.
 * @details Rows: the cap's polar range about the display's Y axis is
 * [beta - t2, beta + t2] (beta = center colatitude). Columns: a cap that
 * reaches either display pole spans all longitudes; otherwise its longitude
 * half-width about the center longitude is asin(sin t2 / sin beta), compared
 * against the clip's column wedge with the clip margin plus one pixel of
 * slack. The angles come from fast_acos and fast_atan2, each comparison
 * widened past their error bounds.
 */
template <int H>
HS_HOT_INLINE inline bool cap_may_touch(const CapClip &cap,
                                        const CapQuery &query) {
  return cap_may_touch_clip_rows<H>(
      cap.clip, query.center.beta, query.half_angle,
      [&](float t2) HS_HOT_INLINE {
        if (query.hoisted)
          return cap_may_touch_clip_columns(query.center, t2,
                                            query.sin_half_angle);
        return cap_may_touch_columns(cap.columns, query.dir, query.center.beta,
                                     t2, query.sin_half_angle);
      });
}

/**
 * @brief Tests a cap against a render clip, deriving the clip's longitude
 *        bounds only when the rows and poles leave the test undecided.
 * @tparam H Canvas height.
 * @param cr Render clip.
 * @param dir Unit cap center.
 * @param half_angle Cap angular radius including raster pad.
 * @param sin_half_angle Sine of the radius clamped to PI.
 * @return False only when the cap misses the clip.
 */
template <int H>
inline bool cap_may_touch_clip(const ClipRegion &cr, const math::Vector &dir,
                               float half_angle, float sin_half_angle) {
  const float beta = math::fast_acos(hs::clamp(dir.y, -1.0f, 1.0f));
  return cap_may_touch_clip_rows<H>(
      cr, beta, half_angle, [&](float t2) HS_HOT_INLINE {
        if (!cr.x_clip().active || cap_reaches_pole(beta, t2))
          return true;
        return cap_may_touch_clip_columns(cap_column_center(cr, dir, beta), t2,
                                          sin_half_angle);
      });
}

/**
 * @brief Exclusive column boundary of an evenly divided, rounded-up chunk.
 * @tparam CHUNKS Positive number of chunks.
 * @param c Zero-based chunk index in [0, CHUNKS).
 * @param lut_n Total column count.
 * @return ceil((c + 1) * lut_n / CHUNKS). Chunk c starts at ceil(c * lut_n / CHUNKS).
 */
template <int CHUNKS> constexpr int chunk_end(int c, int lut_n) {
  static_assert(CHUNKS > 0);
  return ((c + 1) * lut_n + CHUNKS - 1) / CHUNKS;
}

/**
 * @brief Visits the column span of every chunk in a chunk mask, in order.
 * @tparam CHUNKS Number of chunks, in [1, 32].
 * @param lut_n Total column count.
 * @param mask Bit c marks chunk c visible.
 * @param on_visible Called as on_visible(begin, end) for a visible chunk.
 * @param on_hidden Called as on_hidden(begin, end) for a hidden chunk.
 * @details Chunk c spans [chunk_end(c - 1), chunk_end(c)), with chunk -1 ending
 * at 0, so the spans tile [0, lut_n). A span is empty when lut_n < CHUNKS.
 */
template <int CHUNKS, typename OnVisible, typename OnHidden>
HS_HOT_INLINE inline void for_each_chunk_span(int lut_n, uint32_t mask,
                                              OnVisible &&on_visible,
                                              OnHidden &&on_hidden) {
  static_assert(CHUNKS > 0 && CHUNKS <= 32);
  int begin = 0;
  for (int c = 0; c < CHUNKS; ++c) {
    const int end = chunk_end<CHUNKS>(c, lut_n);
    if (mask & (1u << c))
      on_visible(begin, end);
    else
      on_hidden(begin, end);
    begin = end;
  }
}

/**
 * @brief Ring azimuth chunks whose caps pass a reach test, padded for stroke
 * and column rounding.
 * @tparam CHUNKS Number of azimuth chunks, in [1, 31].
 * @tparam CapTest Callable `bool(const math::Vector &mid, float reach,
 *         float sin_reach)`, false only when a cap about `mid` of radius
 *         `reach` cannot light the region.
 * @param reaches The region's cap test.
 * @param basis Ring basis; midpoint azimuths are in its u-w plane.
 * @param theta Ring colatitude about basis.v, radians.
 * @param cos_t cosf(theta).
 * @param sin_t sinf(theta).
 * @param band_r Angular displacement bound including stroke/AA pad.
 * @param thickness Stroke angular width used to widen chunk ownership.
 * @param chunk_cos CHUNKS midpoint azimuth cosines.
 * @param chunk_sin CHUNKS midpoint azimuth sines, paired with chunk_cos.
 * @return Bit c marks visible chunk c; zero when the ring misses the region,
 * and all CHUNKS bits when the pad spans the ring.
 * @details Chunk c owns [ceil(c*n/CHUNKS), ceil((c+1)*n/CHUNKS)) bake columns.
 * The minimum one-chunk pad covers the rounded column overhang.
 */
template <int CHUNKS, typename CapTest>
HS_HOT_INLINE inline uint32_t
chunk_mask_where(CapTest &&reaches, const math::Basis &basis, float theta,
                 float cos_t, float sin_t, float band_r, float thickness,
                 const float *chunk_cos, const float *chunk_sin) {
  static_assert(CHUNKS > 0 && CHUNKS < 32);
  constexpr uint32_t MASK = (1u << CHUNKS) - 1;
  const float chunk_reach = (math::PI_F / CHUNKS) * sin_t + band_r;
  const float sin_reach = sinf(fminf(chunk_reach, math::PI_F));
  uint32_t raw = 0u;
  for (int c = 0; c < CHUNKS; ++c) {
    math::Vector mid =
        (basis.v * cos_t) +
        ((basis.u * chunk_cos[c]) + (basis.w * chunk_sin[c])) * sin_t;
    if (reaches(mid, chunk_reach, sin_reach))
      raw |= 1u << c;
  }
  if (!raw)
    return 0u;
  const float th_lo = theta - band_r;
  const float th_hi = theta + band_r;
  int pad_chunks = CHUNKS;
  if (th_lo > 0.0f && th_hi < math::PI_F) {
    float sin_lo = fminf(sinf(th_lo), sinf(th_hi));
    // A band hugging a pole drives sin_lo to zero; clamp before the cast.
    const float pad_f =
        ceilf(thickness * CHUNKS / (2.0f * math::PI_F * sin_lo));
    pad_chunks = 1 + static_cast<int>(
                         hs::clamp(pad_f, 0.0f, static_cast<float>(CHUNKS)));
  }
  if (2 * pad_chunks >= CHUNKS)
    return MASK;
  uint32_t visible = raw;
  for (int k = 1; k <= pad_chunks; ++k)
    visible |=
        (raw << k) | (raw >> (CHUNKS - k)) | (raw >> k) | (raw << (CHUNKS - k));
  return visible & MASK;
}

/**
 * @brief Ring azimuth chunks reaching a clip, padded for stroke and column rounding.
 * @tparam H Canvas height.
 * @tparam CHUNKS Number of azimuth chunks, in [1, 31].
 * @param clip Render region.
 * @param basis Ring basis; midpoint azimuths are in its u-w plane.
 * @param theta Ring colatitude about basis.v, radians.
 * @param cos_t cosf(theta).
 * @param sin_t sinf(theta).
 * @param band_r Angular displacement bound including stroke/AA pad.
 * @param thickness Stroke angular width used to widen chunk ownership.
 * @param chunk_cos CHUNKS midpoint azimuth cosines.
 * @param chunk_sin CHUNKS midpoint azimuth sines, paired with chunk_cos.
 * @return chunk_mask_where() with cap_may_touch() as the test.
 */
template <int H, int CHUNKS>
HS_HOT_INLINE inline uint32_t
visible_chunk_mask(const ClipRegion &clip, const math::Basis &basis,
                   float theta, float cos_t, float sin_t, float band_r,
                   float thickness, const float *chunk_cos,
                   const float *chunk_sin) {
  const CapClip cap = CapClip::of(clip);
  return chunk_mask_where<CHUNKS>(
      [&](const math::Vector &mid, float reach, float sin_reach) HS_HOT_INLINE {
        return cap_may_touch<H>(cap, CapQuery::at(mid, reach, sin_reach));
      },
      basis, theta, cos_t, sin_t, band_r, thickness, chunk_cos, chunk_sin);
}

/**
 * @brief Conservative test: can a spherical cap reach a render-x window's
 *        columns?
 * @tparam W Even canvas width.
 * @param window Render-x window; an inactive one admits every cap.
 * @param dir Cap center direction (unit vector).
 * @param half_angle Cap angular radius including stroke/AA pad (radians).
 * @param sin_half_angle sinf(min(half_angle, PI)).
 * @return False only when no fragment inside the cap can land in a column of
 * either arm's run of the window.
 * @details The window's two runs lie half a turn apart, so the cap's
 * longitude wedge is compared with them modulo half a turn, with one column
 * of slack as cap_may_touch_clip() takes. Rows are not tested.
 */
template <int W>
HS_HOT_INLINE inline bool
cap_may_touch_window(const Spacetime::TimeWindow &window,
                     const math::Vector &dir, float half_angle,
                     float sin_half_angle) {
  if (!window.active)
    return true;
  return cap_may_touch_columns(cap_window_columns<W>(window), dir,
                               math::fast_acos(hs::clamp(dir.y, -1.0f, 1.0f)),
                               fminf(half_angle, math::PI_F), sin_half_angle);
}

/**
 * @brief cap_may_touch_clip() for a single cap, deriving sin(half_angle).
 * @tparam H Canvas height.
 * @param cr Clip region.
 * @param dir Cap center direction (unit vector).
 * @param half_angle Cap angular radius including stroke/AA pad (radians).
 * @return False only when the cap misses the clip.
 */
template <int H>
inline bool cap_may_touch_clip(const ClipRegion &cr, const math::Vector &dir,
                               float half_angle) {
  return cap_may_touch_clip<H>(cr, dir, half_angle,
                               sinf(fminf(half_angle, math::PI_F)));
}

/** @brief Clip and swept radius shared by a draw's moving caps. */
struct SweptCapClip : CapClip {
  float reach;     /**< Swept radius including raster fringe. */
  float sin_reach; /**< Sine of reach. */
};

/**
 * @brief Hoists the clip bounds and swept radius for a draw.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @param cr Render clip.
 * @param half_angle Cap angular radius, radians.
 * @param sweep Largest arc any cap point moves over the frame, radians.
 * @return Prepared cap test including two pixels of raster fringe.
 */
template <int W, int H>
HS_FLASH_INLINE inline SweptCapClip
make_swept_cap_clip(const ClipRegion &cr, float half_angle, float sweep) {
  constexpr float FRINGE =
      2.0f * std::max(math::PI_F / (H - 1), math::TWO_PI_F / W);
  const float reach = fminf(half_angle + sweep + FRINGE, math::PI_F);
  return {CapClip::of(cr), reach, math::fast_sinf(reach)};
}

/**
 * @brief Tests one center against hoisted swept cap bounds.
 * @tparam H Canvas height.
 * @param cap Prepared clip and swept radius.
 * @param center Unit cap center at the current endpoint.
 * @return False only when the swept cap misses the clip.
 */
template <int H>
HS_NOINLINE_NOCLONE bool cap_may_touch_clip(const SweptCapClip &cap,
                                            const math::Vector &center) {
  return cap_may_touch<H>(cap, CapQuery::at(center, cap.reach, cap.sin_reach));
}

/**
 * @brief Tests a swept cap including two pixels of raster fringe.
 * @tparam W Canvas width in columns.
 * @tparam H Canvas height in rows.
 * @tparam Center Unit direction or CapCenter hoisted against the same clip.
 * @param cr Render clip.
 * @param center Cap center at the current endpoint.
 * @param half_angle Cap angular radius, radians.
 * @param sweep Largest arc any cap point moves over the frame, radians.
 * @return False only when the swept cap misses the clip.
 */
template <int W, int H, typename Center>
HS_FLASH_INLINE inline bool
swept_cap_may_touch_clip(const ClipRegion &cr, const Center &center,
                         float half_angle, float sweep) {
  const auto cap = make_swept_cap_clip<W, H>(cr, half_angle, sweep);
  return cap_may_touch<H>(cap, CapQuery::at(center, cap.reach, cap.sin_reach));
}

/// Outcome of cartesian_quadrant_trail_gate().
enum class CartesianTrailGateResult : uint8_t {
  EXACT_FALLBACK,  ///< Undecided; run the exact gate.
  LATITUDE_REJECT, ///< Rejected by the latitude halfspace.
  MERIDIAN_REJECT, ///< Rejected by the meridian halfspace.
};

/// Unit-y slack covering the renderer's fast_acos row-map error.
inline constexpr float CARTESIAN_LATITUDE_SLACK =
    static_cast<float>(math::FAST_ACOS_MAX_ERROR);

/// Halfspace superset of a segmented quadrant clip.
struct CartesianQuadrantClip {
  float latitude_sign = 0.0f;      ///< +1 for the top half, -1 for the bottom.
  float latitude_threshold = 0.0f; ///< Signed y below this misses the clip.
  float meridian_sign = 0.0f;      ///< +1 or -1 by quadrant column half.
  float meridian_threshold = 0.0f; ///< Signed z below this misses the clip.
  bool active = false;             ///< False when the clip is no quadrant.
};

/**
 * @brief Builds the Cartesian halfspace superset for a segmented quadrant.
 * @tparam W,H Rasterization resolution (pixel grid).
 * @param cr Active clip region.
 * @return Enabled thresholds only for the four hardware quadrant shapes.
 */
template <int W, int H>
static CartesianQuadrantClip
make_cartesian_quadrant_clip(const ClipRegion &cr) {
  CartesianQuadrantClip q;
  if (cr.w != W || cr.h != H || cr.margin < 0 || W % 2 != 0 || H % 2 != 0 ||
      cr.x_end - cr.x_start != W / 2 ||
      (cr.x_start != 0 && cr.x_start != W / 2) ||
      cr.y_end - cr.y_start != H / 2 ||
      (cr.y_start != 0 && cr.y_start != H / 2))
    return q;

  if (cr.y_start == 0) {
    const float boundary = math::DisplayGeometry<H>::row_to_phi(
        static_cast<float>(cr.render_y_end()));
    q.latitude_sign = 1.0f;
    q.latitude_threshold = cosf(fminf(math::PI_F, fmaxf(0.0f, boundary)));
  } else {
    const float boundary = math::DisplayGeometry<H>::row_to_phi(
        static_cast<float>(cr.render_y_start()) - GEODESIC_ROW_AA_PAD);
    q.latitude_sign = -1.0f;
    q.latitude_threshold = -cosf(fminf(math::PI_F, fmaxf(0.0f, boundary)));
  }

  const float half_width =
      math::PI_F * 0.5f + static_cast<float>(cr.margin + COL_FOOTPRINT) *
                              (2.0f * math::PI_F / static_cast<float>(W));
  if (half_width >= math::PI_F)
    return CartesianQuadrantClip{};
  q.meridian_sign = cr.x_start == 0 ? 1.0f : -1.0f;
  q.meridian_threshold = cosf(half_width);
  q.active = true;
  return q;
}

/**
 * @brief Conservatively rejects a geodesic trail outside a Cartesian quadrant.
 * @param clip Precomputed quadrant halfspace thresholds.
 * @param trail Unit-sphere geodesic polyline.
 * @return Rejecting halfspace, or exact fallback for every uncertain case.
 */
HS_O3_BEGIN
static inline CartesianTrailGateResult
cartesian_quadrant_trail_gate(const CartesianQuadrantClip &clip,
                              const Fragments &trail) {
  if (!clip.active || trail.size() < 2)
    return CartesianTrailGateResult::EXACT_FALLBACK;

#ifdef HS_PROFILE_PLOT_STALLS
  hs::DwtStallBatch gate_batch(hs::g_plot_stalls.trail_gate);
#endif
  float latitude_max = -1.0f;
  float max_chord2 = 0.0f;
  for (size_t k = 0; k < trail.size(); ++k) {
    const math::Vector &p = trail[k].pos;
    latitude_max = fmaxf(latitude_max, clip.latitude_sign * p.y);
    if (k > 0) {
      const math::Vector d = p - trail[k - 1].pos;
      max_chord2 = fmaxf(max_chord2, math::dot(d, d));
    }
#ifdef HS_PROFILE_PLOT_STALLS
    gate_batch.step();
#endif
  }

  // Every point on a minor arc lies within half its arc of one endpoint, and
  // arc <= (pi/2)*chord. A unit-normal dot changes by at most angular distance.
  const float slack = (math::PI_F * 0.25f) * sqrtf(max_chord2);
  if (latitude_max + slack <
      clip.latitude_threshold - CARTESIAN_LATITUDE_SLACK) {
#ifdef HS_PROFILE_PLOT_STALLS
    gate_batch.step();
    gate_batch.finish();
#endif
    return CartesianTrailGateResult::LATITUDE_REJECT;
  }

  float meridian_max = -1.0f;
  for (const Fragment &f : trail) {
    meridian_max = fmaxf(meridian_max, clip.meridian_sign * f.pos.z);
#ifdef HS_PROFILE_PLOT_STALLS
    gate_batch.step();
#endif
  }
#ifdef HS_PROFILE_PLOT_STALLS
  gate_batch.step();
  gate_batch.finish();
#endif
  if (meridian_max + slack < clip.meridian_threshold - math::EPS_GEOMETRIC)
    return CartesianTrailGateResult::MERIDIAN_REJECT;
  return CartesianTrailGateResult::EXACT_FALLBACK;
}
HS_O3_END

/**
 * @brief Hoisted per-point screen coordinates and whole-trail cull verdict.
 */
struct TrailGatePrologue {
  const float *rows; /**< Per-point screen rows, one per trail point. */
  const float *cols; /**< Per-point screen columns; null when x-clip is inactive
                      or the row cull rejected the trail. */
  bool rejected;     /**< The whole trail is provably outside the clip. */
};

/**
 * @brief Computes one geodesic trail's per-point rows/columns and applies the
 *        conservative whole-trail row and column culls.
 * @tparam W,H Rasterization resolution (pixel grid).
 * @param cr Active clip region.
 * @param xc Precomputed x-clip predicate for @p cr.
 * @param trail Geodesic fragment polyline (>= 2 unit-position points).
 * @return The hoisted arrays plus whether the trail is culled whole.
 * @details rows and cols are bump-allocated from scratch_arena_a and the helper
 * opens no ScratchScope of its own: they stay valid until the CALLER's scope
 * unwinds, so a caller may keep them alive past the gate.
 */
template <int W, int H>
static HS_HOT_INLINE inline TrailGatePrologue
trail_gate_prologue(const ClipRegion &cr, const ClipRegion::XClip &xc,
                    const Fragments &trail) {
  const size_t n = trail.size();
  auto *rows = scratch_arena_a.allocate_n<float>(n);
#ifdef HS_PROFILE_PLOT_STALLS
  hs::DwtStallBatch gate_batch(hs::g_plot_stalls.trail_gate);
#endif
  float row_lo_t = 1e9f, row_hi_t = -1e9f;
  float min_sp2 = 1.0f;
  float max_chord2 = 0.0f;
  for (size_t k = 0; k < n; ++k) {
    const math::Vector &pt = trail[k].pos;
    rows[k] = y_to_screen_row<H>(pt.y);
    row_lo_t = fminf(row_lo_t, rows[k]);
    row_hi_t = fmaxf(row_hi_t, rows[k]);
    min_sp2 = fminf(min_sp2, 1.0f - pt.y * pt.y);
    if (k > 0) {
      const math::Vector d = pt - trail[k - 1].pos;
      max_chord2 = fmaxf(max_chord2, math::dot(d, d));
    }
#ifdef HS_PROFILE_PLOT_STALLS
    gate_batch.step();
#endif
  }
  // arc <= (pi/2)*chord on [0, pi]; an edge's interior latitude extremum lies
  // within arc/2 of an endpoint and phi is 1-Lipschitz in arc length, so this
  // margin covers every per-edge bulge peak.
  const float max_arc = (math::PI_F * 0.5f) * sqrtf(max_chord2);
  const float row_margin = (max_arc * 0.5f) * math::ROWS_PER_RADIAN<H>;
  if (!cr.could_intersect_y(row_lo_t - row_margin,
                            row_hi_t + row_margin + GEODESIC_ROW_AA_PAD)) {
#ifdef HS_PROFILE_PLOT_STALLS
    gate_batch.step();
    gate_batch.finish();
#endif
    HS_PLOT_RENDER_COUNT(prologue_row_rejects);
    return {rows, nullptr, true};
  }

  float *cols = nullptr;
  if (xc.active) {
    cols = scratch_arena_a.allocate_n<float>(n);
    float cum = 0.0f, cum_lo = 0.0f, cum_hi = 0.0f;
    bool walk_safe = true;
    cols[0] = math::vector_to_column<W>(trail[0].pos);
    for (size_t k = 1; k < n; ++k) {
      cols[k] = math::vector_to_column<W>(trail[k].pos);
      // A geodesic edge sweeps at most W/2 columns, so the short-way delta
      // covers it except near exactly W/2, where its sign is float noise.
      const float d = shift_column_near<W>(cols[k] - cols[k - 1], 0.0f);
      if (std::abs(d) >= W * 0.5f - 3.0f)
        walk_safe = false;
      // Endpoint columns do not bound an edge with a near-horizontal axis.
      // |axis.y| = |cy| / |cross| and |cross| <= 1, so testing the
      // unnormalized cy covers every such edge.
      const math::Vector &ca_pos = trail[k - 1].pos;
      const math::Vector &cb_pos = trail[k].pos;
      if (std::abs(ca_pos.z * cb_pos.x - ca_pos.x * cb_pos.z) < AXIS_Y_EPS)
        walk_safe = false;
      cum += d;
      cum_lo = fminf(cum_lo, cum);
      cum_hi = fmaxf(cum_hi, cum);
#ifdef HS_PROFILE_PLOT_STALLS
      gate_batch.step();
#endif
    }
    // Near a pole the plotted column is float noise, so only cull by the
    // column arc when the whole trail provably stays clear.
    if (walk_safe && sqrtf(fmaxf(0.0f, min_sp2)) - max_arc >= MIN_SIN_PHI) {
      int col_s, col_len;
      finish_col_span<W>(cols[0] + cum_lo, cum_hi - cum_lo, col_s, col_len);
      if (!ClipRegion::arcs_overlap(xc.rs, xc.length(W), col_s, col_len, W)) {
#ifdef HS_PROFILE_PLOT_STALLS
        gate_batch.step();
        gate_batch.finish();
#endif
        HS_PLOT_RENDER_COUNT(prologue_column_rejects);
        return {rows, cols, true};
      }
    }
  }
#ifdef HS_PROFILE_PLOT_STALLS
  gate_batch.step();
  gate_batch.finish();
#endif
  return {rows, cols, false};
}

/** @brief Edge-flag bit: the edge intersects the clip region. */
inline constexpr uint8_t EDGE_VISIBLE = 1u << 0;

/**
 * @brief Gates one geodesic trail's edges against the clip in one hoisted pass.
 * @tparam W,H Rasterization resolution (pixel grid).
 * @tparam PipelineT Pipeline type; must have no world cull stage
 *         (pipeline_hoistable_cull), so the predicate sees the raw points.
 * @param cr Active clip region.
 * @param xc Precomputed x-clip predicate for @p cr.
 * @param trail Geodesic fragment polyline (>= 2 unit-position points).
 * @param bits Output, one byte per edge (trail.size() - 1): 0 = culled, else
 *        EDGE_VISIBLE; valid as rasterize()'s edge_flags input for an open
 *        polyline.
 * @param motion_bound Maximum angular displacement from the endpoint.
 * @return False when no edge is visible; bits are then all zero.
 * @details The hoisted per-point coordinates and the whole-trail culls come
 * from trail_gate_prologue.
 */
HS_O3_BEGIN
template <int W, int H, typename PipelineT>
HS_NOINLINE_NOCLONE static bool
gate_trail_edges(const PipelineT &, const ClipRegion &cr,
                 const ClipRegion::XClip &xc, const Fragments &trail,
                 uint8_t *bits, float motion_bound = 0.0f) {
  static_assert(pipeline_hoistable_cull<PipelineT>(),
                "gate_trail_edges requires a pipeline with no world cull "
                "stage; route others through edge_visible_in_clip");
  const size_t n = trail.size();
  HS_CHECK(n >= 2, "gate_trail_edges: trail has %d points, needs >= 2",
           static_cast<int>(n));
  const size_t edges = n - 1;
  if (motion_bound > 0.0f) {
    const CullRegion region(cr, xc, motion_bound);
    bool any = false;
    for (size_t e = 0; e < edges; ++e) {
      const bool visible =
          geodesic_reaches_region<W, H>(region, trail[e].pos, trail[e + 1].pos);
      bits[e] = visible ? EDGE_VISIBLE : uint8_t{0};
      any = any || visible;
    }
    return any;
  }

  ScratchScope span_guard(scratch_arena_a);
  const TrailGatePrologue pro = trail_gate_prologue<W, H>(cr, xc, trail);
  if (pro.rejected) {
    std::fill_n(bits, edges, uint8_t{0});
    return false;
  }
  const float *rows = pro.rows;
  const float *cols = pro.cols;

  bool any = false;
  for (size_t e = 0; e < edges; ++e) {
    const math::Vector &ea = trail[e].pos;
    const math::Vector &eb = trail[e + 1].pos;

    // Cheap row tier: endpoint rows widened by chord*pi*ROWS_PER_RADIAN/4
    // contain the exact span (phi is 1-Lipschitz in arc, arc <= (pi/2)*chord),
    // so a miss here implies the exact test also misses.
    {
      const math::Vector d = eb - ea;
      const float margin = sqrtf(math::dot(d, d)) *
                           (math::ROWS_PER_RADIAN<H> * math::PI_F * 0.25f);
      if (!cr.could_intersect_y(fminf(rows[e], rows[e + 1]) - margin,
                                fmaxf(rows[e], rows[e + 1]) + margin +
                                    GEODESIC_ROW_AA_PAD)) {
        bits[e] = 0;
        continue;
      }
    }

    const GeodesicEdgeSpan es = make_geodesic_edge_span(ea, eb);
    const bool v = exact_geodesic_edge_visible_hoisted<W, H>(cr, xc, rows, cols,
                                                             e, ea, eb, es);
    bits[e] = v ? EDGE_VISIBLE : uint8_t{0};
    any = any || v;
  }
  return any;
}
HS_O3_END

} // namespace Plot
