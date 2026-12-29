/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <algorithm>
#include "core/render/canvas.h"
#include "core/render/clip.h"
#include "core/render/spacetime/swept_bound.h"
#include "core/render/plot/column_geometry.h"
#include "core/render/plot/cull/region.h"

/** @file column_bounds.h @brief Swept edge culling and column walk frame bounds. */

namespace Plot {

HS_O3_BEGIN

/** @brief Rejects edges whose swept arcs miss a draw's rows and columns.
 * @tparam W Display width.
 * @details Rows use the limits passed to the constructor. Columns use the
 * render band's conservative cull span. */
template <int W> struct SweptEdgeCull {
  float top;                       /**< Upper unit-sphere y limit. */
  float bottom;                    /**< Lower unit-sphere y limit. */
  float outside_first_x = 0.0f;    /**< Outward start-meridian normal x. */
  float outside_first_z = 0.0f;    /**< Outward start-meridian normal z. */
  float outside_first_len = 0.0f;  /**< Norm of the start-meridian normal. */
  float outside_second_x = 0.0f;   /**< Outward end-meridian normal x. */
  float outside_second_z = 0.0f;   /**< Outward end-meridian normal z. */
  float outside_second_len = 0.0f; /**< Norm of the end-meridian normal. */
  MeridianTest test = MeridianTest::NONE; /**< Meridian combination rule. */

  /** @brief Prepares the bounds for one draw.
   * @param columns Render-band column predicate.
   * @param top_y,bottom_y Unit-sphere y limits for culling. */
  HS_HOT_FLASH_MEMBER SweptEdgeCull(const ClipRegion::XClip &columns,
                                    float top_y, float bottom_y)
      : top(top_y), bottom(bottom_y) {
    if (!columns.active)
      return;
    const ColumnBand band = ColumnBand::of(columns);
    const HalfPlanes planes =
        band.half_planes<W>(band.swept_half(W), ColumnBand::SWEPT_ROUNDING);
    test = planes.test();
    if (test != MeridianTest::NONE) {
      const math::Vector first = -planes.first();
      const math::Vector second = -planes.second();
      outside_first_x = first.x;
      outside_first_z = first.z;
      outside_first_len = sqrtf(first.x * first.x + first.z * first.z);
      outside_second_x = second.x;
      outside_second_z = second.z;
      outside_second_len = sqrtf(second.x * second.x + second.z * second.z);
    }
  }

  /** @brief Upper y bound on positions whose splats reach the render rows.
   * @tparam H Display height.
   * @param canvas Frame defining the render rows.
   * @param polar_pad Extra angular reach above the clip, radians.
   * @return Height above the filter margin and angular pad. */
  template <int H>
  HS_HOT_INLINE static float top_of(const Canvas &canvas,
                                    float polar_pad = 0.0f) {
    const float row = float(canvas.clip().y_start - canvas.clip().margin - 1);
    return cosf(
        fmaxf(0.0f, math::DisplayGeometry<H>::row_to_phi(row) - polar_pad));
  }

  /** @brief Highest direction that can light a physical row without tap motion.
   * @param row_phi Polar angle of the row immediately above the display.
   * @return Unit-sphere height including projection error. */
  HS_HOT_FLASH_MEMBER static float physical_top(float row_phi) {
    return cosf(fmaxf(
        0.0f, row_phi - 2.0f * static_cast<float>(math::FAST_ACOS_MAX_ERROR)));
  }

  /** @brief Lower y bound on positions whose splats reach the render rows.
   * @tparam H Display height.
   * @param canvas Frame defining the render rows.
   * @return Unit-sphere height of row `y_end + margin + 1`, capped at row H. */
  template <int H> HS_HOT_INLINE static float bottom_of(const Canvas &canvas) {
    return cosf(std::clamp(
        math::DisplayGeometry<H>::row_to_phi(
            float(std::min(H, canvas.clip().y_end + canvas.clip().margin + 1))),
        0.0f, math::PI_F));
  }

  /** @brief Bounds on positions whose splats reach the render band.
   * @details `ColumnWalkFrame::of` widens the sample cut for tap motion.
   * @tparam H Display height.
   * @param canvas Frame defining the render band.
   * @return The cull. */
  template <int H> static SweptEdgeCull of(const Canvas &canvas) {
    return SweptEdgeCull(canvas.render_x_clip(), top_of<H>(canvas),
                         bottom_of<H>(canvas));
  }

  /** @brief Tests whether every geodesic between points a frame sweeps
   * stays outside the bounds.
   * @param points Captures whose padded convex hull contains a point in
   * each drawn direction.
   * @param count Number of points.
   * @param pad Distance bound from the convex hull before normalization.
   * @return True when no drawn sample can be emitted. */
  HS_HOT_INLINE bool rejects(const math::Vector *points, int count,
                             float pad) const {
    if (count == 2)
      return rejects_hull(points, 2, pad);
    return rejects_variable(points, count, pad);
  }

  /** @brief Tests a trail chain using its midpoint's enclosing chord bound.
   * @param world Unit positions in chain order.
   * @param count Number of positions.
   * @param pad Bound beyond the chain's captured positions.
   * @return True when the padded chain misses the clip. */
  HS_HOT_INLINE bool rejects_chain(const math::Vector *world, int count,
                                   float pad) const {
    const math::Vector &centre = world[count / 2];
    float reach_cosine = 1.0f;
    for (int j = 0; j < count; ++j)
      reach_cosine = fminf(reach_cosine, math::dot(centre, world[j]));
    return rejects(&centre, 1,
                   pad + sqrtf(fmaxf(0.0f, 2.0f - 2.0f * reach_cosine)));
  }

  /** @brief Tests whether every arc an edge sweeps over the frame stays
   * outside the bounds.
   * @param points Both endpoints at the frame's start and end.
   * @param pad Bound on a drawn endpoint's distance from its chord.
   * @return True when no drawn sample of the edge can be emitted. */
  HS_HOT_FLASH_MEMBER bool rejects(const math::Vector (&points)[4],
                                   float pad) const {
    return rejects_hull(points, 4, pad);
  }

private:
  /** @brief Tests a variable-size padded hull against the swept clip.
   * @param points Unit captures.
   * @param count Number of captures.
   * @param pad Distance bound from the captures' convex hull.
   * @return Whether the padded hull misses the clip. */
  HS_HOT_FLASH_MEMBER bool rejects_variable(const math::Vector *points,
                                            int count, float pad) const {
    return rejects_hull(points, count, pad);
  }

  /** @brief Tests whether every capture lies strictly past a meridian plane.
   * @param points Unit captures.
   * @param count Number of captures.
   * @param pad Distance bound from the captures' convex hull.
   * @param nx,nz Horizontal plane normal components (y is zero).
   * @param length Precomputed norm of (nx, 0, nz).
   * @return True when every capture clears the padded meridian. */
  HS_HOT_INLINE static bool beyond_meridian(const math::Vector *points,
                                            int count, float pad, float nx,
                                            float nz, float length) {
    const float margin = pad * length;
    for (int i = 0; i < count; ++i)
      if (!(points[i].x * nx + points[i].z * nz > margin))
        return false;
    return true;
  }

  /** @brief rejects() for any count, inlined so a fixed count unrolls.
   * @param points Captures defining the convex hull before padding.
   * @param count Number of points.
   * @param pad Distance bound from the convex hull before normalization.
   * @return True when no drawn sample can be emitted. */
  HS_HOT_INLINE bool rejects_hull(const math::Vector *points, int count,
                                  float pad) const {
    if (test == MeridianTest::BOTH &&
        (beyond_meridian(points, count, pad, outside_first_x, outside_first_z,
                         outside_first_len) ||
         beyond_meridian(points, count, pad, outside_second_x, outside_second_z,
                         outside_second_len)))
      return true;
    if (test == MeridianTest::EITHER &&
        beyond_meridian(points, count, pad, outside_first_x, outside_first_z,
                        outside_first_len) &&
        beyond_meridian(points, count, pad, outside_second_x, outside_second_z,
                        outside_second_len))
      return true;
    for (int i = 0; i < count; ++i)
      if (points[i].y >= bottom && points[i].y <= top)
        return false;
    const Spacetime::SweptHull hull = Spacetime::swept_hull(points, count, pad);
    float low, high;
    hull.heights(low, high);
    return hull.bounded() && (high < bottom || low > top);
  }
};

/** @brief A draw's column-walk constants: column window trigonometry and the
 *         canvas clip's row and column bounds.
 * @tparam W,H Display dimensions. */
template <int W, int H> struct ColumnWalkFrame {
  float half_sine;       /**< Sine of half a column. */
  float half_cosine;     /**< Cosine of half a column. */
  float full_sine;       /**< Sine of one column. */
  float full_cosine;     /**< Cosine of one column. */
  float top_y;           /**< Highest unit-sphere y the walk emits. */
  float bottom_y;        /**< Lowest unit-sphere y the walk emits. */
  float physical_top_y;  /**< Highest y lighting a physical row without tap
                             motion. */
  SweptEdgeCull<W> cull; /**< The clip's swept-edge bounds. */

  /** @brief Computes the constants of draws into a canvas.
   * @param canvas Frame whose clip bounds the walk.
   * @return The constants. */
  HS_HOT_FLASH_MEMBER static ColumnWalkFrame of(const Canvas &canvas) {
    using Geometry = math::DisplayGeometry<H>;
    constexpr float PROJECTION_ERROR =
        2.0f * static_cast<float>(math::FAST_ACOS_MAX_ERROR);
    // One column of sweep can shift a tap by this much even pole to pole.
    constexpr float TAP_MOTION_ARC =
        math::RADIANS_PER_COLUMN<W> + PROJECTION_ERROR * (1.0f + 2.0f / W);
    const float top =
        SweptEdgeCull<W>::template top_of<H>(canvas, TAP_MOTION_ARC);
    const float row = float(canvas.clip().y_end + canvas.clip().margin);
    const float pad = fmaxf(Geometry::RADIANS_PER_ROW, TAP_MOTION_ARC);
    const float bottom =
        cosf(fminf(math::PI_F, Geometry::row_to_phi(row) + pad));
    return {sinf(0.5f * math::RADIANS_PER_COLUMN<W>),
            cosf(0.5f * math::RADIANS_PER_COLUMN<W>),
            sinf(math::RADIANS_PER_COLUMN<W>),
            cosf(math::RADIANS_PER_COLUMN<W>),
            top,
            bottom,
            SweptEdgeCull<W>::physical_top(
                math::DisplayGeometry<H>::row_to_phi(-1.0f)),
            SweptEdgeCull<W>(canvas.render_x_clip(), top, bottom)};
  }
};

namespace detail {
/** @brief One arm pass's walk over the columns an edge can light. */
struct ColumnSegment {
  int start = 0;    /**< First column in walk order. */
  int count = 0;    /**< Columns to walk. */
  int deadline = 0; /**< Columns walked unlit before the walk gives up. */
};

/** @brief A column's position relative to a modelled longitude arc. */
struct ColumnArcPosition {
  /** Wrapped distance from the arc's start in its direction, columns. */
  float offset;
  /** Absolute endpoint separation, columns. */
  float extent;
};

} // namespace detail

HS_O3_END

} // namespace Plot
