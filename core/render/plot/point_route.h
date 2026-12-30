/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <type_traits>
#include <cstdint>
#include <limits>
#include <utility>

#include "core/color/color.h"
#include "core/engine/concepts.h"
#include "core/math/3dmath.h"
#include "core/math/math_constants.h"
#include "core/math/periodic.h"
#include "core/math/pixel_mapping.h"
#include "core/platform/attributes.h"
#include "core/render/canvas.h"
#include "core/render/filter/screen_anti_alias.h"
#include "core/render/plot/column_geometry.h"
#include "core/render/plot/cull/region.h"
#include "core/render/spacetime.h"
#include "core/render/spacetime/crossing.h"

/**
 * @file point_route.h
 * @brief Plot::PointRoute: clip gate and closed-form column-time splat for
 * single points with bounded polynomial motion over the frame.
 */

namespace Plot {

/**
 * @brief Plots single points, each at the frame fraction its column is lit.
 * @tparam W Canvas width in columns.
 * @tparam H Canvas height in rows.
 * @details A point moves from its world position at t = 0 to t = 1 along
 * the endpoint chord, with a quadratic departure when plot() takes a middle offset. Both endpoints are
 * projected once, and the projected column and row are taken as linear in t
 * between them, so each arm pass is one division
 * (Spacetime::screen_crossings()). The pass is splatted through the sink's own
 * anti-alias stage at its position then. Taps share that position within the
 * physical tolerance; faster motion and arm cuts extrapolate projected velocity.
 *
 * Over a frame in which a point moves an arc `m`, a rigid rotation's path
 * leaves its chord by at most `m^2 / 8`, and the projected path leaves the
 * line between the projected endpoints by about `m^2 cos(phi) / (8 sin(phi))`
 * of arc at colatitude `phi`. Departure and tap error are measured in
 * physical row-pitch pixels: azimuth displacement is scaled by sin(phi).
 * Paths exceeding BEND_PIXELS are projected in analytically sized pieces.
 * Captured quadratic paths reaching a displayed pole row are evaluated at
 * each column's own time.
 */
template <int W, int H> class PointRoute {
public:
  /** @brief Bounds projected speed in physical row-pitch pixels per frame.
   * @param dx,dy Column and row velocities.
   * @param row_lo,row_hi Latitude range of the trajectory.
   * @return Sum of the physical horizontal and vertical speed bounds. */
  HS_HOT_INLINE static float physical_speed(float dx, float dy, float row_lo,
                                            float row_hi) {
    const float equator = math::phi_to_y<H>(math::PI_F * 0.5f);
    const float nearest = hs::clamp(equator, row_lo, row_hi);
    const int row = hs::clamp(static_cast<int>(floorf(nearest)), 0, H - 1);
    const float sine =
        row <= equator && row + 1 >= equator
            ? 1.0f
            : fmaxf(math::TrigLUT<W, H>::sin_phi[row],
                    math::TrigLUT<W, H>::sin_phi[std::min(row + 1, H - 1)]);
    return fabsf(dy) + fabsf(dx) * sine * math::RADIANS_PER_COLUMN<W> *
                           math::ROWS_PER_RADIAN<H>;
  }

  /**
   * @brief Prepares the frame's clip gate.
   * @param canvas Canvas the frame draws into; its render clip is gated.
   * @param motion Bound on any point's displacement from its frame end.
   * @details With temporal sampling disabled the frame is drawn at t = 1 and
   * @p motion is ignored.
   */
  HS_FLASH_MEMBER void prepare(const Canvas &canvas, float motion) {
    clip_stamp = canvas.clip_key();
    timed = !Spacetime::flat_surface();
    math::TrigLUT<W, H>::ensure();
    const float reach = timed ? motion : 0.0f;
    const ClipRegion &clip = canvas.clip();

    // Tap rows floor(y) and floor(y) + 1 reach [first, last) for y in
    // (first - 1, last).
    const int first_row = clip.render_y_start();
    const int last_row = clip.render_y_end();
    north_limit =
        cosf(fmaxf(math::y_to_phi<H>(float(first_row - 1)) - ROW_SLACK, 0.0f));
    south_limit =
        cosf(fminf(math::y_to_phi<H>(float(last_row)) + ROW_SLACK, math::PI_F));
    projection_floor = fmaxf(BEND_PIXELS / math::ROWS_PER_RADIAN<H>,
                             fminf(math::TrigLUT<W, H>::sin_phi[0],
                                   math::TrigLUT<W, H>::sin_phi[H - 1]) -
                                 math::RADIANS_PER_ROW<H> - ROW_SLACK);
    constexpr float INF = std::numeric_limits<float>::infinity();
    y_max = first_row > 0 ? north_limit + reach : INF;
    y_min = last_row < H ? south_limit - reach : -INF;

    const ClipRegion::XClip &columns = canvas.render_x_clip();
    column_test = MeridianTest::NONE;
    if (!columns.active)
      return;
    const ColumnBand band = ColumnBand::of(columns);
    const HalfPlanes planes =
        band.half_planes<W>(band.point_half(W), COLUMN_SLACK);
    if (planes.test() == MeridianTest::NONE)
      return;
    low_x = cosf(planes.start);
    low_z = sinf(planes.start);
    high_x = cosf(planes.end);
    high_z = sinf(planes.end);
    column_reach = reach;
    column_test = planes.test();
  }

  /**
   * @brief Plots one point at each arm pass.
   * @tparam Sink Screen sink or pipeline whose float `plot()` splats through
   *         Filter::Screen::AntiAlias and whose integer `plot()` writes one
   *         pixel.
   * @tparam Start Callable `() -> math::Vector`.
   * @tparam Shade Callable `() -> Color4`, or `(float t) -> Color4` for a
   *         point whose color changes over the frame.
   * @param sink Prepared sink.
   * @param canvas Destination canvas.
   * @param end World position at t = 1, unit length.
   * @param start Returns the world position at t = 0, unit length and within
   *        the prepared motion of @p end; per-frame motion must be less than
   *        pi radians. Called only for timed points that may reach the clip.
   * @param shade Returns the point's color and opacity; pure, called only for
   *        points that are plotted: at most once, or at each pass's time when
   *        it takes the frame fraction.
   */
  template <typename Sink, typename Start, typename Shade>
  HS_HOT_INLINE void plot(Sink &sink, Canvas &canvas, const math::Vector &end,
                          Start &&start, Shade &&shade) const {
    plot<Sink, Start, Shade, false>(sink, canvas, end,
                                    std::forward<Start>(start),
                                    std::forward<Shade>(shade), {});
  }

  /** @brief Plots a trajectory with a captured quadratic departure.
   * @tparam Sink,Start,Shade Destination, trajectory and shading callables.
   * @tparam CURVED Whether the midpoint departure may be nonzero.
   * @param sink,canvas Destination.
   * @param end World endpoint.
   * @param start World frame-start evaluator.
   * @param shade Sample color evaluator.
   * @param middle_offset Mid-frame departure from the endpoint chord.
   * @details The world path is the normalized endpoint chord plus
   * `4 t (1 - t) middle_offset` at frame fraction t. */
  template <typename Sink, typename Start, typename Shade, bool CURVED = true>
  HS_HOT_FLASH_MEMBER void
  plot(Sink &sink, Canvas &canvas, const math::Vector &end, Start &&start,
       Shade &&shade, const math::Vector &middle_offset) const {
    check_clip(canvas);
    plot_point<Sink, Start, Shade, CURVED>(sink, canvas, end, start, shade,
                                           middle_offset);
  }

  /** @brief Plots a straight trajectory through an ITCM-resident entry.
   * @tparam Sink,Start,Shade Destination, trajectory and shading callables.
   * @param sink,canvas Destination.
   * @param end World endpoint.
   * @param start World frame-start evaluator.
   * @param shade Sample color evaluator. */
  template <typename Sink, typename Start, typename Shade>
  HS_HOT_ITCM_MEMBER void plot_resident(Sink &sink, Canvas &canvas,
                                        const math::Vector &end, Start &&start,
                                        Shade &&shade) const {
    check_clip(canvas);
    plot_point<Sink, Start, Shade, false>(sink, canvas, end, start, shade, {});
  }

  /** @brief Routes a batch of straight trajectories through one cached-flash entry.
   * @tparam Sink,Samples Destination and sample enumerator.
   * @param sink,canvas Destination.
   * @param samples Calls its visitor with each endpoint, start evaluator and shader. */
  template <typename Sink, typename Samples>
  HS_HOT_FLASH_MEMBER
#if defined(ARDUINO) && defined(__GNUC__) && !defined(__clang__) &&            \
    defined(__OPTIMIZE_SIZE__)
      __attribute__((optimize("no-peel-loops", "no-split-paths")))
#endif
      void plot_batch(Sink &sink, Canvas &canvas, Samples &&samples) const {
    check_clip(canvas);
    samples([&](const math::Vector &end, auto &start, auto &shade)
                HS_HOT_INLINE {
                  plot_point<Sink, std::remove_reference_t<decltype(start)>,
                             std::remove_reference_t<decltype(shade)>, false>(
                      sink, canvas, end, start, shade, {});
                });
  }

private:
  /** @brief Requires the render clip captured by prepare().
   * @param canvas Destination of a plot or batch. */
  HS_HOT_INLINE void check_clip(const Canvas &canvas) const {
    HS_CHECK(clip_stamp == canvas.clip_key(),
             "point route not prepared for this clip");
  }

  /** @brief Culls a timed trajectory and projects its endpoints.
   * @param origin,end Unit world endpoints.
   * @param offset Mid-frame departure from the endpoint chord.
   * @param low,high End-point distances to the column clip planes.
   * @param a,b Projections on success, with a's column unwrapped against b.
   * @return True if the path can reach the prepared clip. */
  HS_ITCM_MEMBER bool project_timed(const math::Vector &origin,
                                    const math::Vector &end,
                                    const math::Vector &offset, float low,
                                    float high, math::PixelCoords &a,
                                    math::PixelCoords &b) const {
    if (!inside_columns(low, high, 0.0f) &&
        !reaches_path_columns(origin, low, high, offset))
      return false;
    const bool north = origin.y > north_limit && end.y > north_limit;
    const bool south = origin.y < south_limit && end.y < south_limit;
    if (north || south) {
      const float limit = north ? north_limit : -south_limit;
      const float y = north ? fminf(origin.y, end.y) + fminf(offset.y, 0.0f)
                            : -fmaxf(origin.y, end.y) - fmaxf(offset.y, 0.0f);
      const float horizontal =
          fmaxf(sqrtf(origin.x * origin.x + origin.z * origin.z),
                sqrtf(end.x * end.x + end.z * end.z)) +
          sqrtf(offset.x * offset.x + offset.z * offset.z);
      if (limit >= 0.0f && y > 0.0f &&
          horizontal * horizontal * limit * limit <
              y * y * (1.0f - limit * limit))
        return false;
    }
    b = math::vector_to_pixel<W, H>(end);
    a = math::vector_to_pixel<W, H>(origin);
    a.x = math::nearest_copy(a.x, b.x, float(W));
    return true;
  }

  /** @brief Routes a trajectory through the prepared point samples.
   * @tparam Sink,Start,Shade Destination, trajectory and shading callables.
   * @tparam CURVED Enables the midpoint departure.
   * @param sink,canvas Destination.
   * @param end World endpoint.
   * @param start World frame-start evaluator.
   * @param shade Sample color evaluator.
   * @param middle_offset Mid-frame departure from the endpoint chord. */
  template <typename Sink, typename Start, typename Shade, bool CURVED>
  HS_HOT_INLINE void
  plot_point(Sink &sink, Canvas &canvas, const math::Vector &end, Start &start,
             Shade &shade, const math::Vector &middle_offset) const {
    const math::Vector offset = CURVED ? middle_offset : math::Vector{};
    if (end.y > y_max || end.y < y_min)
      return;
    const float low = low_x * end.z - low_z * end.x;
    const float high = end.x * high_z - end.z * high_x;
    if (!inside_columns(low, high, -column_reach))
      return;
    constexpr bool TIMED_SHADE = std::is_invocable_v<Shade &, float>;
    if (!timed) {
      const math::PixelCoords b = math::vector_to_pixel<W, H>(end);
      Color4 c;
      if constexpr (TIMED_SHADE)
        c = shade(1.0f);
      else
        c = shade();
      sink.plot(canvas, b.x, b.y, c.color, 0.0f, c.alpha);
      return;
    }
    const math::Vector origin = start();
    math::PixelCoords a, b;
    if (!project_timed(origin, end, offset, low, high, a, b))
      return;
    if (a.x == b.x && a.y == b.y && math::dot(offset, offset) == 0.0f) {
      Color4 c;
      if constexpr (TIMED_SHADE) {
        const int left = static_cast<int>(floorf(b.x));
        if (b.x != float(left) && (left + 1) % (W / 2) == 0) {
          plot_stationary_seam(sink, canvas, b, left, shade);
          return;
        }
        c = shade(Spacetime::SamplingSurface<W>::time(b.x));
      } else
        c = shade();
      sink.plot(canvas, b.x, b.y, c.color, 0.0f, c.alpha);
      return;
    }
    Color4 c;
    bool shaded = false;
    auto shade_once = [&](float t) HS_HOT_FLASH_MEMBER -> const Color4 & {
      if constexpr (TIMED_SHADE) {
        c = shade(t);
      } else if (!shaded) {
        c = shade();
        shaded = true;
      }
      return c;
    };
    if constexpr (CURVED) {
      if ((math::DisplayGeometry<H>::HAS_NORTH_POLE ||
           math::DisplayGeometry<H>::HAS_SOUTH_POLE) &&
          reaches_pole_row(origin, end, offset)) {
        plot_pole_columns(sink, canvas, origin, end, offset, shade_once);
        return;
      }
    }
    const float dx = b.x - a.x, dy = b.y - a.y;
    const float physical_gain = (1.0f + math::PI_F) * math::ROWS_PER_RADIAN<H>;
    const float norm2 = 1.0f - 0.25f * math::dot(end - origin, end - origin);
    const float offset2 = math::dot(offset, offset);
    bool chord_holds = offset2 == 0.0f && small_chord(origin, end);
    float chord_acceleration = -1.0f;
    if (chord_holds) {
      Spacetime::count_geometry<
          &Spacetime::GeometryCounters::point_small_chords>();
    } else {
      float minimum_horizontal2 = 0.0f;
      const float acceleration =
          projected_acceleration(origin, end, 0.0f, &minimum_horizontal2);
      if (minimum_horizontal2 >= projection_floor * projection_floor * norm2)
        chord_acceleration = acceleration;
      const float remaining = BEND_PIXELS - acceleration * 0.125f;
      chord_holds =
          remaining >= 0.0f &&
          offset2 * (physical_gain * physical_gain + remaining * remaining) <=
              norm2 * remaining * remaining;
    }
    if (!chord_holds) {
      constexpr float CURVE_ERROR = 0.002f;
      const float ignored_error =
          offset2 > 0.0f && offset2 * (physical_gain * physical_gain +
                                       CURVE_ERROR * CURVE_ERROR) <=
                                norm2 * CURVE_ERROR * CURVE_ERROR
              ? CURVE_ERROR
              : 0.0f;
      plot_pieces(sink, canvas, origin, end, a, b, shade_once, offset,
                  ignored_error, chord_acceleration);
      return;
    }
    Spacetime::count_geometry<
        &Spacetime::GeometryCounters::point_capture_solves>();
    Spacetime::screen_crossings<W>(
        a, b, [&](const Spacetime::ScreenCrossing &capture) HS_HOT_INLINE {
          emit(sink, canvas, capture, shade_once(capture.time), dx, dy);
        });
  }

public:
  /// Largest departure, in pixels, of a projected piece from its line.
  static constexpr float BEND_PIXELS = 0.02f;

  /** @brief Certifies the physical curvature bound of a short world chord.
   * @param origin,end Unit frame endpoints.
   * @return Whether projected_acceleration() is at most eight BEND_PIXELS.
   * @details For squared chord length m2 <= 0.01, both physical second
   * derivatives are bounded by 2 m2 / (norm2 rho). A second certificate
   * bounds longitude by its horizontal cross product and bounds each
   * latitude term by half the limit. Both certificates use squared bounds. */
  HS_HOT_INLINE static bool small_chord(const math::Vector &origin,
                                        const math::Vector &end) {
    const math::Vector delta = end - origin;
    const float m2 = math::dot(delta, delta);
    const float norm2 = 1.0f - 0.25f * m2;
    const float horizontal2 = delta.x * delta.x + delta.z * delta.z;
    const float rho2 =
        fmaxf(0.0f, fminf(origin.x * origin.x + origin.z * origin.z,
                          end.x * end.x + end.z * end.z) -
                        0.25f * horizontal2);
    const float gain = math::ROWS_PER_RADIAN<H> / (4.0f * BEND_PIXELS);
    if (m2 <= 0.01f && m2 * m2 * (gain * gain) <= rho2 * norm2 * norm2)
      return true;
    if (!(rho2 > 0.0f && norm2 > 0.0f))
      return false;
    const float cross = origin.x * delta.z - origin.z * delta.x;
    const float cross2 = cross * cross;
    const float dot0 = origin.x * delta.x + origin.z * delta.z;
    const float dot_max = fmaxf(fabsf(dot0), fabsf(dot0 + horizontal2));
    const float y = fmaxf(fabsf(origin.y), fabsf(end.y));
    const float limit = 8.0f * BEND_PIXELS / math::ROWS_PER_RADIAN<H>;
    const float limit2 = limit * limit;
    const float rho6 = rho2 * rho2 * rho2;
    const float norm4 = norm2 * norm2;
    return 4.0f * cross2 * dot_max * dot_max <= limit2 * norm2 * rho6 &&
           cross2 * cross2 * y * y <= 0.25f * limit2 * norm4 * rho6 &&
           m2 * m2 * m2 <= 0.25f * limit2 * norm4 * norm4;
  }

  /**
   * @brief Bounds projected chord acceleration in physical row-pitch pixels.
   * @param origin,end Unit directions at the frame endpoints.
   * @param horizontal_floor Lower horizontal norm of the visible latitudes.
   * @param minimum_horizontal2 Receives the squared horizontal norm at
   *        the chord's closest approach, when requested.
   * @return Bound on either projected second derivative, with longitude
   *         scaled by the direction's horizontal norm.
   * @details For a chord q, longitude acceleration is
   * `-2 cross(q_h, q_h') dot(q_h, q_h') / |q_h|^4`.
   * The closest horizontal approach bounds the denominator over the span.
   * A span of duration T departs from its projected chord by at most
   * acceleration times T squared divided by eight.
   */
  HS_HOT_INLINE static float
  projected_acceleration(const math::Vector &origin, const math::Vector &end,
                         float horizontal_floor = 0.0f,
                         float *minimum_horizontal2 = nullptr) {
    const math::Vector v = end - origin;
    const float v2 = math::dot(v, v);
    if (!(v2 > 0.0f)) {
      if (minimum_horizontal2)
        *minimum_horizontal2 = origin.x * origin.x + origin.z * origin.z;
      return 0.0f;
    }
    const float norm2 = fmaxf(0.0f, 1.0f - 0.25f * v2);
    const auto [horizontal_v2, dot0, distance2] =
        Spacetime::closest_horizontal_approach(origin, v.x, v.z);
    if (minimum_horizontal2)
      *minimum_horizontal2 = distance2;
    const float rho2 =
        fmaxf(distance2, horizontal_floor * horizontal_floor * norm2);
    if (!(rho2 > 0.0f && norm2 > 0.0f))
      return std::numeric_limits<float>::infinity();
    const float cross = origin.x * v.z - origin.z * v.x;
    const float dot1 = dot0 + horizontal_v2;
    const float dot_max = fmaxf(fabsf(dot0), fabsf(dot1));
    const float dot_min =
        dot0 * dot1 <= 0.0f ? 0.0f : fminf(fabsf(dot0), fabsf(dot1));
    const float peak_dot =
        hs::clamp(fabsf(cross) * math::INV_SQRT_2, dot_min, dot_max);
    const float peak_rho2 =
        horizontal_v2 > 0.0f
            ? (peak_dot * peak_dot + cross * cross) / horizontal_v2
            : rho2;
    const float rho3 = rho2 * sqrtf(rho2);
    const float longitude =
        horizontal_floor * horizontal_floor * norm2 > distance2
            ? 2.0f * fabsf(cross) * dot_max / (sqrtf(norm2) * rho3)
        : peak_rho2 > 0.0f ? 2.0f * fabsf(cross) * peak_dot /
                                 (sqrtf(norm2 * peak_rho2) * peak_rho2)
                           : 0.0f;
    const float latitude =
        cross * cross * fmaxf(fabsf(origin.y), fabsf(end.y)) / (norm2 * rho3) +
        v2 * sqrtf(v2) / (norm2 * norm2);
    return fmaxf(longitude, latitude) * math::ROWS_PER_RADIAN<H>;
  }

private:
  /** @brief Whether a captured curve can reach a pole row's angular support.
   * @param origin,end Unit world endpoints.
   * @param offset Mid-frame departure from the endpoint chord.
   * @return Whether the horizontal-norm bound reaches the pole support. */
  static bool reaches_pole_row(const math::Vector &origin,
                               const math::Vector &end,
                               const math::Vector &offset) {
    const auto approach = Spacetime::closest_horizontal_approach(
        origin, end.x - origin.x, end.z - origin.z);
    const float departure = sqrtf(offset.x * offset.x + offset.z * offset.z);
    const float support =
        sinf(math::RADIANS_PER_ROW<H>) * (1.0f + offset.magnitude());
    return approach.distance2 <= (support + departure) * (support + departure);
  }

  /** @brief Emits a captured polar curve at each column's own frame time.
   * @tparam Sink,Shade Screen sink and timed color callable.
   * @param sink,canvas Destination.
   * @param origin,end Unit world endpoints.
   * @param offset Mid-frame departure from the endpoint chord.
   * @param shade Returns color and opacity at the frame fraction. */
  template <typename Sink, typename Shade>
  HS_FLASH_MEMBER static void
  plot_pole_columns(Sink &sink, Canvas &canvas, const math::Vector &origin,
                    const math::Vector &end, const math::Vector &offset,
                    Shade &shade) {
    using Splat = Filter::Screen::AntiAlias<W, H>;
    Filter::Screen::detail::PixelTapPass pass{sink, canvas};
    for_each_render_column<W>(
        canvas, 0, W, [&](int, int column, float t) HS_HOT_INLINE {
          const auto point =
              (origin + (end - origin) * t + offset * (4.0f * t * (1.0f - t)))
                  .normalized();
          const auto position = math::vector_to_pixel<W, H>(point);
          const auto taps =
              Filter::Screen::splat_taps<W, H>(position.x, position.y);
          if ((column != taps.x0 && column != taps.x1) ||
              (!taps.y0_physical && !taps.y1_physical))
            return;
          const auto &color = shade(t);
          if constexpr (requires { requires Sink::column_taps_ready; })
            sink.plot_column_at(canvas, position, column, color.color, 0.0f,
                                color.alpha, t);
          else
            Splat::column_taps(position.x, position.y, color.color, 0.0f,
                               color.alpha, column, pass);
        });
  }

  /// Arc added to the gated rows for fast_acos's error.
  static constexpr float ROW_SLACK =
      2.0f * static_cast<float>(math::FAST_ACOS_MAX_ERROR);
  /// Arc added to the gated columns for fast_atan2's error.
  static constexpr float COLUMN_SLACK =
      2.0f * static_cast<float>(math::FAST_ATAN2_MAX_ERROR);

  /** @brief Applies the prepared band predicate to its meridian distances.
   * @param low,high Signed distances from the band's meridians.
   * @param limit Minimum admitted distance including motion padding.
   * @return Whether the distances reach the band. */
  HS_HOT_INLINE bool inside_columns(float low, float high, float limit) const {
    if (column_test == MeridianTest::NONE)
      return true;
    const bool after_low = low >= limit;
    const bool before_high = high >= limit;
    return column_test == MeridianTest::BOTH ? after_low && before_high
                                             : after_low || before_high;
  }

  /** @brief Whether a quadratic path can enter the prepared column band.
   * @param start Unit frame-start endpoint.
   * @param low,high Frame-end meridian distances.
   * @param offset Midpoint departure from their chord.
   * @return False when a separating meridian excludes the entire path. */
  HS_HOT_INLINE bool reaches_path_columns(const math::Vector &start, float low,
                                          float high,
                                          const math::Vector &offset) const {
    const float low_bound = fmaxf(low, low_x * start.z - low_z * start.x) +
                            fmaxf(0.0f, low_x * offset.z - low_z * offset.x);
    const float high_bound = fmaxf(high, start.x * high_z - start.z * high_x) +
                             fmaxf(0.0f, offset.x * high_z - offset.z * high_x);
    return inside_columns(low_bound, high_bound, 0.0f);
  }

  /** @brief Emits a stationary point straddling an arm seam.
   * @tparam Sink,Shade Destination and timed color callable.
   * @param sink,canvas Destination.
   * @param b Projected pixel position.
   * @param left Left tap column index before wrapping.
   * @param shade Sample color evaluator. */
  template <typename Sink, typename Shade>
  HS_FLASH_MEMBER void plot_stationary_seam(Sink &sink, Canvas &canvas,
                                            const math::PixelCoords &b,
                                            int left, Shade &shade) const {
    using Splat = Filter::Screen::AntiAlias<W, H>;
    Filter::Screen::detail::PixelTapPass pass{sink, canvas};
    for (int tap = left; tap <= left + 1; ++tap) {
      const int column = math::fast_wrap(tap, W);
      const Color4 own = shade(Spacetime::SamplingSurface<W>::time(column));
      Splat::column_taps(b.x, b.y, own.color, 0.0f, own.alpha, column, pass);
    }
  }

  /**
   * @brief Splats crossings of physically bounded trajectory pieces.
   * @param sink Prepared sink.
   * @param canvas Destination canvas.
   * @param origin,end World positions at t = 0 and t = 1.
   * @param a,b Their projections, columns unwrapped against each other.
   * @param shade Returns the point's color and opacity at a frame fraction.
   * @param middle_offset Quadratic world departure from the endpoint chord.
   * @param ignored_error Physical error reserved for an omitted tiny departure.
   * @param chord_acceleration Reusable projected acceleration, or -1 when
   *        the projection floor requires measuring the chord again.
   * @details The shader borrows the caller's color cache for this draw.
   * The physical curvature bound selects the number of pieces.
   * Each piece passes every arm crossing it owns to `emit()`.
   */
  template <typename Sink>
  HS_FLASH_MEMBER void
  plot_pieces(Sink &sink, Canvas &canvas, const math::Vector &origin,
              const math::Vector &end, const math::PixelCoords &a,
              const math::PixelCoords &b,
              FunctionRef<const Color4 &(float)> shade,
              const math::Vector &middle_offset, float ignored_error,
              float chord_acceleration) const {
    const float offset =
        ignored_error > 0.0f ? 0.0f : middle_offset.magnitude();
    const int curves =
        offset > 0.0f
            ? std::max(2, static_cast<int>(ceilf(
                              sqrtf(2.0f * offset * math::ROWS_PER_RADIAN<H> /
                                    BEND_PIXELS))))
            : 1;
    const math::Vector chord = end - origin;
    math::Vector from_world = origin;
    math::PixelCoords from = a;
    for (int curve = 0; curve < curves; ++curve) {
      const float begin = float(curve) / float(curves);
      const float finish = float(curve + 1) / float(curves);
      const math::Vector to_world =
          curve + 1 == curves
              ? end
              : (origin + chord * finish +
                 middle_offset * (4.0f * finish * (1.0f - finish)))
                    .normalized();
      const float acceleration =
          curves == 1 && chord_acceleration >= 0.0f
              ? chord_acceleration
              : projected_acceleration(from_world, to_world, projection_floor);
      const int pieces = static_cast<int>(ceilf(
          fminf(float(W),
                fmaxf(1.0f, sqrtf(acceleration /
                                  (8.0f * (BEND_PIXELS - ignored_error)))))));
      const math::Vector span = to_world - from_world;
      const math::Vector start_world = from_world;
      const float step = (finish - begin) / float(pieces);
      constexpr float HALF = W / 2.0f;
      constexpr float SUPPORT =
          1.001f + COLUMN_SLACK / math::RADIANS_PER_COLUMN<W>;
      const float low = (fminf(a.x, b.x) - SUPPORT) / HALF;
      const float high = (fmaxf(a.x, b.x) + SUPPORT) / HALF;
      const float arm = floorf(low);
      const float first = low - arm;
      const float last = high - arm;
      // The horizontal projection of a straight chord stays in the minor arc.
      const bool bounded = curves == 1 && pieces > 2 && high - low < 1.0f;
      bool have_from = true;
      auto project_knot = [&](int knot) HS_HOT_INLINE {
        return math::vector_to_pixel<W, H>(
            (start_world + span * (float(knot) / float(pieces))).normalized());
      };
      for (int k = 1; k <= pieces; ++k) {
        const float t0 = begin + float(k - 1) * step;
        const float t1 = k == pieces ? finish : begin + float(k) * step;
        if (bounded && (t1 < first || t0 > last) && t0 > last - 1.0f) {
          have_from = false;
          continue;
        }
        if (!have_from) {
          from = project_knot(k - 1);
          from.x = math::nearest_copy(from.x, a.x, float(W));
          have_from = true;
        }
        Spacetime::count_geometry<
            &Spacetime::GeometryCounters::point_piece_evaluations>();
        math::PixelCoords to =
            curve + 1 == curves && k == pieces ? b : project_knot(k);
        to.x = math::nearest_copy(to.x, from.x, float(W));
        const float dx = (to.x - from.x) / (t1 - t0),
                    dy = (to.y - from.y) / (t1 - t0);
        Spacetime::count_geometry<
            &Spacetime::GeometryCounters::point_capture_solves>();
        Spacetime::screen_crossings<W>(
            from, to, t0, t1, Spacetime::FrameEnds::BOTH,
            [&](const Spacetime::ScreenCrossing &capture) HS_HOT_INLINE {
              emit(sink, canvas, capture, shade(capture.time), dx, dy, t0, t1);
            });
        from = to;
      }
      from_world = to_world;
    }
  }

public:
  /**
   * @brief Splats one arm pass.
   * @param sink Prepared sink.
   * @param canvas Destination canvas.
   * @param capture The pass.
   * @param c Color and opacity.
   * @param dx,dy Column and row motion per frame at the pass.
   * @param t0,t1 Time interval owned by this trajectory piece.
   * @details Taps within BEND_PIXELS physical error can share the crossing
   * position. A piece covering part of the frame uses half that tolerance.
   * The complete support spans at most 1 / abs(W/2 - dx) frame fractions
   * from the crossing. Faster motion and arm cuts use each tap's column time.
   */
  template <typename Sink>
  HS_ITCM_MEMBER static void
  emit(Sink &sink, Canvas &canvas, const Spacetime::ScreenCrossing &capture,
       const Color4 &c, float dx, float dy, float t0 = 0.0f, float t1 = 1.0f) {
    math::PixelCoords position = capture.position;
    if (position.x < -float(W) || position.x >= 2.0f * W)
      position.x = math::centered_remainder(position.x, float(W));

    constexpr float HALF = W / 2.0f;
    const float approach = HALF - dx;
    const float tap_error =
        t0 == 0.0f && t1 == 1.0f ? BEND_PIXELS : 0.5f * BEND_PIXELS;
    const float allowance = tap_error * approach;
    const bool shared =
        fabsf(dy) + fabsf(dx) * math::RADIANS_PER_COLUMN<W> *
                        math::ROWS_PER_RADIAN<H> <=
            allowance ||
        physical_speed(dx, dy, position.y, position.y) <= allowance;
    const float fraction = position.x - floorf(position.x);
    const float lag = fmaxf(fraction, 1.0f - fraction);
    if (!Spacetime::SamplingSurface<W>::near_arm_seam(position.x) &&
        approach > 0.0f && shared && capture.time - lag / approach >= t0 &&
        capture.time + lag / approach < t1) {
      sink.plot(canvas, position.x, position.y, c.color, 0.0f, c.alpha);
      return;
    }
    emit_columns(sink, canvas, capture, position, c, dx, dy, t0, t1);
  }

private:
  /** @brief Emits the complete column support of a moving splat.
   * @tparam Sink Prepared screen sink.
   * @param sink,canvas Destination.
   * @param capture Solved arm pass.
   * @param position Unwrapped screen position at the pass.
   * @param c Color and opacity.
   * @param dx,dy Projected frame velocity.
   * @param t0,t1 Time interval owned by the trajectory piece. */
  template <typename Sink>
  HS_HOT_FLASH_MEMBER static void
  emit_columns(Sink &sink, Canvas &canvas,
               const Spacetime::ScreenCrossing &capture,
               const math::PixelCoords &position, const Color4 &c, float dx,
               float dy, float t0, float t1) {
    constexpr float HALF = W / 2.0f;
    const float approach = HALF - dx;
    using Splat = Filter::Screen::AntiAlias<W, H>;
    Filter::Screen::detail::PixelTapPass pass{sink, canvas};
    if (fabsf(approach) < 1e-6f)
      return;
    // |x(t(column)) - column| < 1 is the complete linear splat support.
    const int arm =
        static_cast<int>(floorf(position.x / HALF - capture.time + 0.5f));
    const float center =
        arm * HALF +
        HALF * (position.x - dx * capture.time - arm * HALF) / approach;
    const float radius = HALF / fabsf(approach);
    const int first = std::max(static_cast<int>(ceilf(center - radius)),
                               static_cast<int>(ceilf((arm + t0) * HALF)));
    const int last = std::min(static_cast<int>(floorf(center + radius)),
                              static_cast<int>(ceilf((arm + t1) * HALF)) - 1);
    for_each_render_column<W>(canvas, first, last - first + 1,
                              [&](int, int column, float at) HS_HOT_INLINE {
                                const float lag = at - capture.time;
                                float x = position.x + dx * lag;
                                if (x < -float(W) || x >= 2.0f * W)
                                  x = math::centered_remainder(x, float(W));
                                Splat::column_taps(x, position.y + dy * lag,
                                                   c.color, 0.0f, c.alpha,
                                                   column, pass);
                              });
  }

  ClipRegion::Key<>
      clip_stamp{}; ///< Clip captured by prepare(); zero if absent.
  float north_limit =
      1.0f; ///< Unit y of the northernmost splat reaching the render rows.
  float south_limit =
      -1.0f; ///< Unit y of the southernmost splat reaching the render rows.
  float projection_floor = 0.0f; ///< Horizontal norm of the visible pole cap.
  float y_max = 0.0f;            ///< Largest unit y that may reach the clip.
  float y_min = 0.0f;            ///< Smallest unit y that may reach the clip.
  float low_x = 0.0f;        ///< Unit x of the band's first bounding meridian.
  float low_z = 0.0f;        ///< Unit z of the band's first bounding meridian.
  float high_x = 0.0f;       ///< Unit x of the band's last bounding meridian.
  float high_z = 0.0f;       ///< Unit z of the band's last bounding meridian.
  float column_reach = 0.0f; ///< Motion admitted outside the meridians.
  MeridianTest column_test = MeridianTest::NONE; ///< Column gate combination.
  bool timed = false; ///< Whether the frame is drawn at column time.
};

} // namespace Plot
