/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <type_traits>
#include <utility>
#include "core/engine/concepts.h"
#include "core/math/fast_math.h"
#include "core/render/spacetime/field.h"
#include "core/render/shading.h"
#include "core/color/color.h"
#include "core/render/canvas.h"
#include "core/platform/platform.h"
#include "core/render/scan/polar_rows.h"
#include "core/render/scan/raster.h"

/**
 * @file shader.h
 * @brief Scan::Shader: full-screen per-pixel shaders with SSAA.
 */

namespace Scan {

/** @brief Inverse latitude map for the visible equatorial band.
 * @tparam W Screen width.
 * @tparam H Screen height. */
template <int W, int H> struct CollapseRows {
  float start;  ///< Height at the beginning of the sweep.
  float finish; ///< Height at the end of the sweep.

  /** @param scale Visible fraction of the sphere. */
  explicit CollapseRows(float scale) : start(scale), finish(scale) {}

  /** @brief Interpolates centered height samples with a closed preset handoff.
   * @param scale Eased height of the current step.
   * @param step Current step in [0, frames].
   * @param frames Departure duration.
   * @param easing Transition curve.
   * @param incoming Whether the new preset has been adopted. */
  HS_SIZE_FLASH_MEMBER CollapseRows(float scale, int step, int frames,
                                    EasingFn easing, bool incoming)
      : CollapseRows(scale) {
    if (Spacetime::flat_surface() || step <= 0 || step >= frames ||
        scale <= 0.0f)
      return;
    const auto boundary = [&](int neighbor) {
      const float progress =
          hs::clamp(easing(float(neighbor) / frames), 0.0f, 1.0f);
      const float adjacent =
          incoming ? 2.0f * progress - 1.0f : 1.0f - 2.0f * progress;
      return adjacent <= 0.0f ? 0.0f : 0.5f * (scale + adjacent);
    };
    start = step == 1 && !incoming ? 1.0f : boundary(step - 1);
    finish = step + 1 == frames && incoming ? 1.0f : boundary(step + 1);
  }

  /** @brief Inverse latitude scale at one sweep time. */
  struct Column {
    float inverse; ///< Reciprocal height, or zero at the blackout.

    /** @param y Screen row.
     * @param sine Sine of the source polar angle when visible.
     * @param cosine Cosine of the source polar angle when visible.
     * @return Whether this row samples the source. */
    HS_HOT_INLINE bool latitude(int y, float &sine, float &cosine) const {
      if (inverse == 1.0f) {
        sine = math::TrigLUT<W, H>::sin_phi[y];
        cosine = math::TrigLUT<W, H>::cos_phi[y];
        return true;
      }
      constexpr float EQUATOR = math::PI_F * 0.5f;
      const float phi =
          EQUATOR + (math::PhiLUT<H>::data[y] - EQUATOR) * inverse;
      if (inverse == 0.0f || phi < 0.0f || phi > math::PI_F)
        return false;
      math::poly_sincosf_0_pi(phi, sine, cosine);
      return true;
    }
  };

  /** @param x Absolute canvas column.
   * @return Latitude map when the column is lit. */
  HS_HOT_INLINE Column column(int x) const {
    const float scale = start + (finish - start) * Spacetime::column_time<W>(x);
    return {scale >= std::numeric_limits<float>::min() ? 1.0f / scale : 0.0f};
  }
};

/**
 * @brief Full-screen per-pixel shaders with SAMPLES× SSAA.
 * @details Ordinary shaders assign premultiplied colors. Crumble blends
 * displaced pixels by tap coverage and draw_column_times_over() composites
 * by source alpha. Entry points take no pipeline and do not read
 * canvas.debug(). An open TimeWindowScope limits walk_grid, walk_object_grid,
 * draw_grid and the vertex/fragment draw overload to its render-x window.
 * The other entry points draw across the clip.
 */
struct Shader {
  // --- Shared SSAA helpers ---------------------------------------------------
  /**
   * @brief Per-draw sub-pixel trig for the 2×2 SSAA sample grid, derived from
   *        the resident engine trig LUT.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @details Samples sit at constant quarter-row and quarter-column angular
   * offsets from the calibrated integer-pixel lookup tables.
   */
  template <int W, int H> struct SsaaGrid {
    static constexpr int WIDTH = W;  /**< Column lookup-table extent. */
    static constexpr int HEIGHT = H; /**< Row lookup-table extent. */
    /** @brief Sub-pixel samples per pixel supplied by the 2×2 grid. */
    static constexpr int SAMPLES = 4;

    float sin_phi[2]; /**< Current row's sin(phi) at y+0.25 [0] / y-0.25 [1]. */
    float cos_phi[2]; /**< Current row's cos(phi) at y+0.25 [0] / y-0.25 [1]. */
    float cos_dtheta; /**< cos of the ±0.25 px column rotation. */
    float sin_dtheta; /**< sin of the ±0.25 px column rotation. */
    float cos_dphi;   /**< cos of the ±0.25 px row rotation. */
    float sin_dphi;   /**< sin of the ±0.25 px row rotation. */

    /// Precomputes the quarter-pixel row and column rotations.
    SsaaGrid() {
      constexpr float D_THETA = 0.5f * math::PI_F / static_cast<float>(W);
      const float d_phi = 0.25f * math::RADIANS_PER_ROW<H>;
      cos_dtheta = cosf(D_THETA);
      sin_dtheta = sinf(D_THETA);
      cos_dphi = cosf(d_phi);
      sin_dphi = sinf(d_phi);
    }

    /**
     * @brief Loads the two phi trig pairs for pixel row y from the LUT.
     * @param y Pixel row.
     */
    void set_row(int y) {
      const float sy = math::TrigLUT<W, H>::sin_phi[y];
      const float cy = math::TrigLUT<W, H>::cos_phi[y];
      // Row 0 = y+0.25, row 1 = y-0.25 (the 2×2 grid's centered ±0.25 offsets).
      sin_phi[0] = sy * cos_dphi + cy * sin_dphi;
      cos_phi[0] = cy * cos_dphi - sy * sin_dphi;
      sin_phi[1] = sy * cos_dphi - cy * sin_dphi;
      cos_phi[1] = cy * cos_dphi + sy * sin_dphi;
    }

    /**
     * @brief World-space unit vector for sample i of pixel x in the current
     *        row (see set_row).
     * @param x Pixel column.
     * @param i Sample index in [0, SAMPLES); the low bit selects the column
     * offset (±0.25 px) and bit 1 the row offset (±0.25 px).
     * @return Unit sample direction.
     */
    math::Vector at(int x, int i) const {
      const float st = math::TrigLUT<W, H>::sin_theta[x];
      const float ct = math::TrigLUT<W, H>::cos_theta(x);
      // Column 0 (i&1==0) = x+0.25, column 1 = x-0.25.
      const float s = (i & 1) ? -sin_dtheta : sin_dtheta;
      const float sin_theta = st * cos_dtheta + ct * s;
      const float cos_theta = ct * cos_dtheta - st * s;
      const float sp = sin_phi[(i >> 1) & 1];
      return math::Vector(sp * cos_theta, cos_phi[(i >> 1) & 1],
                          sp * sin_theta);
    }

    /**
     * @brief Object-space unit vector for sample i of a pixel in the current
     *        row, in its column's object frame.
     * @param column The pixel's column frame.
     * @param i Sample index, as for at(int, int).
     * @return Unit sample direction.
     */
    HS_HOT_INLINE math::Vector at(const ObjectColumn &column, int i) const {
      const float sp = sin_phi[(i >> 1) & 1];
      const float cp = cos_phi[(i >> 1) & 1];
      const float a = sp * cos_dtheta;
      const float t = (i & 1) ? -sp * sin_dtheta : sp * sin_dtheta;
      return math::Vector(
          a * column.radial.x + t * column.tangent.x + cp * column.up.x,
          a * column.radial.y + t * column.tangent.y + cp * column.up.y,
          a * column.radial.z + t * column.tangent.z + cp * column.up.z);
    }
  };

  /**
   * @brief Validates the clip region against the LUT domain.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @param cr Clip region whose bounds are checked against the LUT extents.
   * @details Clip bounds must fit both the canvas and row lookup tables.
   */
  template <int W, int H> static void check_lut_domain(const ClipRegion &cr) {
    HS_CHECK(cr.x_start >= 0 && cr.x_end <= W && cr.render_y_start() >= 0 &&
                 cr.render_y_end() <= H,
             "scan clip region outside the canvas and trig LUT domain");
  }
  // --------------------------------------------------------------------------

private:
  /** @brief Validates a traversal and initializes its row lookup tables.
   * @tparam W Canvas width.
   * @tparam H Canvas height.
   * @param canvas Destination canvas.
   * @return Validated clip region. */
  template <int W, int H>
  HS_SIZE_FLASH_MEMBER static const ClipRegion &
  begin_traversal(Canvas &canvas) {
    check_canvas_dims<W, H>(canvas);
    math::TrigLUT<W, H>::ensure();
    const auto &clip = canvas.clip();
    check_lut_domain<W, H>(clip);
    return clip;
  }

  template <typename Sample> static Pixel average_four(Sample &&sample) {
    float red = 0.0f, green = 0.0f, blue = 0.0f;
    for (int i = 0; i < 4; ++i) {
      const Color4 color = sample(i);
      red += color.color.r * color.alpha;
      green += color.color.g * color.alpha;
      blue += color.color.b * color.alpha;
    }
    return {round_linear_channel(red * 0.25f),
            round_linear_channel(green * 0.25f),
            round_linear_channel(blue * 0.25f)};
  }

  /** @brief Premultiplied color and alpha. */
  struct Premultiplied {
    float r = 0.0f; ///< Red times alpha.
    float g = 0.0f; ///< Green times alpha.
    float b = 0.0f; ///< Blue times alpha.
    float a = 0.0f; ///< Alpha.
  };

  /** @brief Premultiplies a straight-alpha color.
   * @param color Straight-alpha color.
   * @return Its premultiplied channels. */
  static Premultiplied premultiply(const Color4 &color) {
    return {color.color.r * color.alpha, color.color.g * color.alpha,
            color.color.b * color.alpha, color.alpha};
  }

  /** @brief Composites a premultiplied color over a pixel.
   * @param under Destination pixel.
   * @param over Premultiplied source.
   * @return over + under · (1 − over.a). */
  static Pixel composite_over(const Pixel &under, const Premultiplied &over) {
    const float keep = 1.0f - over.a;
    return Pixel(round_linear_channel(over.r + under.r * keep),
                 round_linear_channel(over.g + under.g * keep),
                 round_linear_channel(over.b + under.b * keep));
  }

  // Shared traversal for typed shader entry points.
  template <int W, int H, int SAMPLES, typename ShaderFn,
            typename RowFn = std::nullptr_t>
  HS_O3_FN __attribute__((always_inline)) static void
  draw_typed(Canvas &canvas, ShaderFn &&shader, RowFn &&begin_row = nullptr) {
    // SsaaGrid::at() provides the four +/-0.25-pixel positions.
    static_assert(SAMPLES == 1 || SAMPLES == 4,
                  "Scan::Shader SSAA supports only SAMPLES == 1 or 4");
    auto sample = [&](const math::Vector &v, int x, int y) {
      if constexpr (std::is_invocable_v<ShaderFn &, const math::Vector &, int,
                                        int>)
        return shader(v, x, y);
      else
        return shader(v);
    };
    constexpr bool PREMULTIPLIED =
        std::is_same_v<std::decay_t<decltype(sample(
                           std::declval<const math::Vector &>(), 0, 0))>,
                       Pixel>;
    const auto &cr = begin_traversal<W, H>(canvas);
    const auto xc = cr.x_clip();

    if constexpr (SAMPLES == 1) {
      for (int y = cr.render_y_start(); y < cr.render_y_end(); ++y) {
        if constexpr (!std::is_same_v<RowFn, std::nullptr_t>)
          begin_row(y);
        const float sp = math::TrigLUT<W, H>::sin_phi[y];
        const float cp = math::TrigLUT<W, H>::cos_phi[y];
        walk_clip_columns<W>(xc, [&](int x) {
          math::Vector v =
              math::Vector(sp * math::TrigLUT<W, H>::cos_theta(x), cp,
                           sp * math::TrigLUT<W, H>::sin_theta[x]);
          if constexpr (PREMULTIPLIED)
            canvas(x, y) = sample(v, x, y);
          else {
            Color4 color = sample(v, x, y);
            canvas(x, y) = color.color * color.alpha;
          }
        });
      }
    } else {
      SsaaGrid<W, H> grid;

      for (int y = cr.render_y_start(); y < cr.render_y_end(); ++y) {
        if constexpr (!std::is_same_v<RowFn, std::nullptr_t>)
          begin_row(y);
        grid.set_row(y);
        walk_clip_columns<W>(xc, [&](int x) {
          canvas(x, y) =
              average_four([&](int i) { return sample(grid.at(x, i), x, y); });
        });
      }
    }
  }

  template <bool TEMPORARY = false, typename ShaderFn>
  HS_HOT_INLINE static decltype(auto)
  sample_latitude(ShaderFn &shader, float cos_theta, float sin_theta,
                  float sin_phi, float cos_phi) {
    if constexpr (std::is_invocable_v<ShaderFn &, float, float>)
      return shader(sin_phi, cos_phi);
    else {
      math::Vector view(sin_phi * cos_theta, cos_phi, sin_phi * sin_theta);
      if constexpr (TEMPORARY)
        return shader(std::move(view));
      else
        return shader(std::as_const(view));
    }
  }

  template <int W, int H, bool TEMPORARY = false, typename ShaderFn,
            typename Rows = math::TrigLUT<W, H>>
  HS_HOT_INLINE static decltype(auto)
  sample_column(ShaderFn &shader, float cos_theta, float sin_theta, int y,
                const Rows &rows = {}) {
    return sample_latitude<TEMPORARY>(shader, cos_theta, sin_theta,
                                      rows.sin_phi[y], rows.cos_phi[y]);
  }

  static Pixel displayed(const Pixel &pixel) { return pixel; }
  static Pixel displayed(const Color4 &color) {
    return color.color * color.alpha;
  }

  // Shades one column's clipped rows with its prepared shader.
  template <int W, int H, typename ShaderFn, typename Rows>
  __attribute__((always_inline)) static void
  shade_column(Canvas &canvas, int x, ShaderFn &&shader, const Rows &rows) {
    const auto &clip = canvas.clip();
    Pixel *const pixels = canvas.data();
    const int end = clip.render_y_end();
    const float cos_theta = math::TrigLUT<W, H>::cos_theta(x);
    const float sin_theta = math::TrigLUT<W, H>::sin_theta[x];
    int first = 0;
    bool last = false;
    if constexpr (requires { rows.column_stride(0); }) {
      const auto arc = clip.x_clip();
      const int arm = x < W / 2 ? 0 : W / 2;
      first = arc.active && arc.rs <= x ? std::max(arm, arc.rs) : arm;
      last = x + 1 == arm + W / 2 || (arc.active && x + 1 == arc.re);
    }
    for (int y = clip.render_y_start(); y < end; ++y) {
      if constexpr (requires { rows.contains(y); }) {
        if (!rows.contains(y)) {
          pixels[y * W + x] = Pixel{};
          continue;
        }
      }
      int step = 1;
      if constexpr (requires { rows.column_stride(y); }) {
        step = rows.column_stride(y);
        if ((x & (step - 1)) && x != first && !last)
          continue;
      }
      Pixel *line = pixels + y * W;
      const Pixel right =
          displayed(sample_column<W, H>(shader, cos_theta, sin_theta, y, rows));
      line[x] = right;
      if constexpr (requires { rows.column_stride(y); }) {
        if (step > 1) {
          const int left = std::max(first, (x - 1) & -step);
          const auto start = line[left];
          for (int j = left + 1; j < x; ++j)
            line[j] =
                start.lerp16(right, frac_to_q16(float(j - left) / (x - left)));
        }
      }
    }
  }

  template <int W, int H, typename ShaderFn>
  HS_HOT_INLINE static void shade_column(Canvas &canvas, int x,
                                         ShaderFn &&shader,
                                         const CollapseRows<W, H> &rows) {
    using Lut = math::TrigLUT<W, H>;
    const auto column = rows.column(x);
    const auto &clip = canvas.clip();
    const float ct = Lut::cos_theta(x), st = Lut::sin_theta[x];
    Pixel *const pixels = canvas.data();
    for (int y = clip.render_y_start(); y < clip.render_y_end(); ++y) {
      float sine, cosine;
      pixels[y * W + x] =
          column.latitude(y, sine, cosine)
              ? displayed(sample_latitude(shader, ct, st, sine, cosine))
              : Pixel{};
    }
  }

  template <int W, int H, typename ShaderFn>
  HS_HOT_FLASH_MEMBER static void shade_column(Canvas &canvas, int x,
                                               ShaderFn &&shader,
                                               const MeltRows<W, H> &rows) {
    using Lut = math::TrigLUT<W, H>;
    if (rows.time == (rows.incoming ? 1.0f : 0.0f)) {
      shade_column<W, H>(canvas, x, shader, Lut{});
      return;
    }
    if (rows.time == (rows.incoming ? 0.0f : 1.0f))
      return;
    const auto flow = rows.column(x);
    const auto &clip = canvas.clip();
    const float ct = Lut::cos_theta(x), st = Lut::sin_theta[x];
    Pixel *const pixels = canvas.data();
    const int first = std::max(clip.render_y_start(), flow.first());
    const int end = std::min(clip.render_y_end(), flow.end());
    for (int y = first; y < end; ++y) {
      if constexpr (std::is_invocable_v<ShaderFn &, float, float>) {
        const auto p = flow.latitude(y);
        pixels[y * W + x] = displayed(shader(p.sine, p.cosine));
      } else {
        pixels[y * W + x] = displayed(shader(flow.source(y, ct, st)));
      }
    }
  }

  template <int W, int H, typename ShaderFn>
  static void shade_column(Canvas &canvas, int x, ShaderFn &&shader,
                           const CrumbleRows<W, H> &rows) {
    using Lut = math::TrigLUT<W, H>;
    if (rows.incoming && rows.time == 0.0f)
      return; // The destination clip has already been cleared.
    if (rows.time == 0.0f || (rows.incoming && rows.time == 1.0f))
      shade_column<W, H>(canvas, x, shader, Lut{});
    else
      rows.crumble_column(
          canvas, x,
          [&](int y) {
            return sample_column<W, H>(shader, Lut::cos_theta(x),
                                       Lut::sin_theta[x], y);
          },
          [](const auto &color) { return displayed(color); });
  }

  template <int W, int H, typename PrepareTime, typename Prepare, typename Rows>
  HS_HOT_FLASH_MEMBER static void
  shade_column_time(Canvas &canvas, int c, bool near, bool far,
                    PrepareTime &prepare_time, Prepare &prepare,
                    const Rows &rows) {
    auto &&state = prepare_time(c);
    auto column_for = [&] {
      if constexpr (requires { prepare(state); })
        return prepare(state);
      else
        return [&](int x) { return prepare(state, x); };
    }();
    for (int arm = 0; arm < 2; ++arm) {
      if (arm ? far : near) {
        const int x = c + arm * (W / 2);
        shade_column<W, H>(canvas, x, column_for(x), rows);
      }
    }
  }

public:
  /** @brief Shades columns with one prepared callable per column.
   * @tparam W Canvas width.
   * @tparam H Canvas height.
   * @tparam Prepare Callable taking an absolute column and returning its shader.
   * @param canvas Destination canvas.
   * @param prepare Prepares a shader accepting a unit sphere direction or
   * sine and cosine of the row polar angle, and returning Color4 or a Pixel
   * already premultiplied by its alpha.
   * @tparam Rows Polar angle lookup table. Rows excluded by optional
   * `contains(y)` render black. Optional `column_stride(y)` sets power-of-two spacing
   * with interpolation across skipped columns.
   * @param rows Screen row mapping. MeltRows and CrumbleRows require a
   * cleared destination clip. */
  template <int W, int H, typename Prepare, typename Rows = math::TrigLUT<W, H>>
  HS_HOT_FLASH_MEMBER static void
  draw_columns(Canvas &canvas, Prepare &&prepare, const Rows &rows = {}) {
    const auto &clip = begin_traversal<W, H>(canvas);
    walk_clip_columns<W>(clip.x_clip(), [&](int x) {
      shade_column<W, H>(canvas, x, prepare(x), rows);
    });
  }

  /** @brief Shades columns with one prepared state per sweep time.
   * @tparam W Canvas width.
   * @tparam H Canvas height.
   * @tparam PrepareTime Callable taking a first-arm column `c` and returning
   * state at `Spacetime::SamplingSurface<W>::time(c)`.
   * @tparam Prepare Callable binding the state to a column shader factory, or
   * taking the state and an absolute column to produce its shader.
   * @param canvas Destination canvas.
   * @param prepare_time Prepares the state columns `c` and `c + W / 2` share,
   * once for whichever of them the clip admits.
   * @param prepare Prepares a column's shader from its time's state; the
   * shader takes what draw_columns()'s does.
   * @tparam Rows Polar angle lookup table. Rows excluded by optional
   * `contains(y)` render black. Optional `column_stride(y)` sets power-of-two spacing
   * with interpolation across skipped columns.
   * @param rows Screen row mapping. MeltRows and CrumbleRows require a
   * cleared destination clip. */
  template <int W, int H, typename PrepareTime, typename Prepare,
            typename Rows = math::TrigLUT<W, H>>
  HS_HOT_FLASH_MEMBER static void
  draw_column_times(Canvas &canvas, PrepareTime &&prepare_time,
                    Prepare &&prepare, const Rows &rows = {}) {
    const auto &clip = begin_traversal<W, H>(canvas);
    walk_clip_column_times<W>(
        clip.x_clip(), [&](int c, bool near, bool far) HS_HOT_INLINE {
          shade_column_time<W, H>(canvas, c, near, far, prepare_time, prepare,
                                  rows);
        });
  }

  /**
   * @brief Composites column shaders source-over the canvas, one prepared
   *        state per sweep time.
   * @tparam W Canvas width.
   * @tparam H Canvas height.
   * @tparam SAMPLES Samples per pixel: 1, or 4 on the 2x2 grid.
   * @tparam PrepareTime Callable taking a first-arm column and returning the
   *         state its two columns share.
   * @tparam Prepare Callable `(state, x)` returning column x's shader.
   * @param canvas Destination canvas.
   * @param prepare_time Prepares the state of each admitted sweep time.
   * @param prepare Binds a column's shader returning straight-alpha Color4;
   *        with one sample it takes what draw_columns()'s shaders take, with
   *        four it takes a unit direction.
   * @details The samples' premultiplied color and alpha resolve over the
   * pixel's footprint before one composite: out = src + dst · (1 − src.a).
   */
  template <int W, int H, int SAMPLES = 1, typename PrepareTime,
            typename Prepare>
  HS_FLASH_MEMBER static void draw_column_times_over(Canvas &canvas,
                                                     PrepareTime &&prepare_time,
                                                     Prepare &&prepare) {
    static_assert(SAMPLES == 1 || SAMPLES == 4,
                  "draw_column_times_over: one sample or the 2x2 grid");
    const ClipRegion &clip = begin_traversal<W, H>(canvas);
    const int y_begin = clip.render_y_start();
    const int y_end = clip.render_y_end();
    [[maybe_unused]] const SsaaGrid<W, H> grid;
    walk_clip_column_times<W>(clip.x_clip(), [&](int c, bool near, bool far) {
      auto &&state = prepare_time(c);
      for (int arm = 0; arm < 2; ++arm) {
        if (!(arm ? far : near))
          continue;
        const int x = c + arm * (W / 2);
        auto shader = prepare(state, x);
        const float cos_theta =
            SAMPLES == 1 ? math::TrigLUT<W, H>::cos_theta(x) : 0.0f;
        const float sin_theta =
            SAMPLES == 1 ? math::TrigLUT<W, H>::sin_theta[x] : 0.0f;
        for (int y = y_begin; y < y_end; ++y) {
          Premultiplied source;
          if constexpr (SAMPLES == 1) {
            source = premultiply(
                sample_column<W, H, true>(shader, cos_theta, sin_theta, y));
          } else {
            SsaaGrid<W, H> row = grid;
            row.set_row(y);
            for (int i = 0; i < SAMPLES; ++i) {
              const Premultiplied s = premultiply(shader(row.at(x, i)));
              source.r += s.r;
              source.g += s.g;
              source.b += s.b;
              source.a += s.a;
            }
            constexpr float MEAN = 1.0f / SAMPLES;
            source = {source.r * MEAN, source.g * MEAN, source.b * MEAN,
                      source.a * MEAN};
          }
          canvas(x, y) = composite_over(canvas(x, y), source);
        }
      }
    });
  }

  /**
   * @brief Full-screen per-pixel shader with SAMPLES× SSAA from a single
   *        callable.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam SAMPLES Number of sub-pixel samples per pixel (1 disables SSAA).
   * @tparam ShaderFn Callable shader(const Vector &v), optionally with integer
   *         pixel coordinates as shader(v, x, y); returns Color4 or a Pixel
   *         already premultiplied by its alpha.
   * @param canvas Destination canvas.
   * @param shader Maps a world-space unit vector to a final color; invoked
   *               SAMPLES× per pixel at sub-pixel offsets and averaged.
   */
  template <int W, int H, int SAMPLES = 1, typename ShaderFn>
  HS_O3_FN static void draw(Canvas &canvas, ShaderFn &&shader) {
    draw_typed<W, H, SAMPLES>(canvas, static_cast<ShaderFn &&>(shader));
  }

  /**
   * @brief Direct typed shader draw whose traversal executes from cached flash.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam SAMPLES Number of sub-pixel samples per pixel (1 disables SSAA).
   * @tparam ShaderFn Callable shader(const Vector &v), optionally with integer
   *         pixel coordinates as shader(v, x, y); returns Color4 or a Pixel
   *         already premultiplied by its alpha.
   * @tparam RowFn Row callback type or `std::nullptr_t` for no callback.
   * @param canvas Destination canvas.
   * @param shader Maps a world-space unit vector to a color. Each pixel
   *               averages SAMPLES calls at sub-pixel offsets.
   * @param begin_row Optional callable (int y), invoked once before each row.
   * @details The callable remains statically bound and is inlined into this
   * instantiation; only its code placement differs from draw().
   */
  template <int W, int H, int SAMPLES = 1, typename ShaderFn,
            typename RowFn = std::nullptr_t>
  HS_HOT_FLASH_MEMBER static void draw_cached(Canvas &canvas, ShaderFn &&shader,
                                              RowFn &&begin_row = nullptr) {
    draw_typed<W, H, SAMPLES>(canvas, static_cast<ShaderFn &&>(shader),
                              static_cast<RowFn &&>(begin_row));
  }

  /**
   * @brief Full-screen per-pixel shader with SAMPLES× SSAA and a split
   *        vertex/fragment shader.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam SAMPLES Number of sub-pixel samples per pixel (1 disables SSAA).
   * @param canvas Destination canvas.
   * @param fragment_shader Receives the grid direction and a fragment with
   *        an independent copy of that direction in `pos` for each sample.
   * @param vertex_shader Seeds the fragment once at the pixel center. Writes
   *        to `pos` are discarded.
   */
  template <int W, int H, int SAMPLES = 1>
  static void draw(Canvas &canvas, FragmentShaderRef fragment_shader,
                   VertexShaderRef vertex_shader) {
    static_assert(SAMPLES == 1 || SAMPLES == 4,
                  "Scan::Shader SSAA supports only SAMPLES == 1 or 4");
    HS_CHECK(vertex_shader,
             "Scan::Shader::draw requires a non-null vertex_shader");
    HS_CHECK(fragment_shader,
             "Scan::Shader::draw requires a non-null fragment_shader");
    auto seed = [&](Fragment &f) {
      const math::Vector center = f.pos;
      vertex_shader(f);
      f.pos = center;
    };
    auto shade = [&](Fragment &frag_base, const auto &grid, int x) {
      if constexpr (SAMPLES == 1) {
        const math::Vector v = frag_base.pos;
        fragment_shader(v, frag_base);
        return frag_base.color.color * frag_base.color.alpha;
      } else {
        return average_four([&](int i) {
          const math::Vector v = grid.at(x, i);
          Fragment sub_frag = frag_base;
          sub_frag.pos = v;
          fragment_shader(v, sub_frag);
          return sub_frag.color;
        });
      }
    };
    draw_grid<W, H>(canvas, seed, shade);
  }

  /**
   * @brief Full-screen draw handing the effect the whole per-pixel body.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam VertexFn Callable VertexFn(Fragment&) — per-pixel seed.
   * @tparam PixelFn Callable PixelFn(Fragment&, const SsaaGrid<W,H>&, int x)
   *         -> Pixel — computes the finished (already premultiplied) pixel.
   * @param canvas Destination canvas.
   * @param vertex_shader Per-pixel shader, called once at the pixel center.
   * @param pixel_shader Owns the pixel: receives the seeded fragment, the
   *        sub-pixel SSAA grid for the current row, and the pixel column, and
   *        returns the final (premultiplied) pixel.
   * @details Writes only the columns the canvas's TimeWindowScope admits.
   */
  template <int W, int H, typename VertexFn, typename PixelFn>
  HS_O3_FN static void draw_grid(Canvas &canvas, VertexFn &&vertex_shader,
                                 PixelFn &&pixel_shader) {
    walk_grid<W, H>(canvas,
                    [&](const math::Vector &center, const auto &grid, int x) {
                      Fragment frag_base;
                      frag_base.pos = center;
                      vertex_shader(frag_base);
                      return pixel_shader(frag_base, grid, x);
                    });
  }

  /**
   * @brief Full-screen SSAA-grid traversal without fragment construction.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam PixelFn Callable (const Vector&, const SsaaGrid<W,H>&, int) -> Pixel.
   * @param canvas Destination canvas.
   * @param pixel_shader Computes the premultiplied pixel from its center,
   *        current row's subpixel grid, and column.
   * @details Writes only the columns the canvas's TimeWindowScope admits.
   */
  template <int W, int H, typename PixelFn>
  HS_O3_FN __attribute__((always_inline)) static void
  walk_grid(Canvas &canvas, PixelFn &&pixel_shader) {
    const auto &cr = begin_traversal<W, H>(canvas);
    const Spacetime::TimeWindow window = canvas.time_window();
    const auto xc = cr.x_clip();
    SsaaGrid<W, H> grid;
    for (int y = cr.render_y_start(); y < cr.render_y_end(); ++y) {
      const float sp = math::TrigLUT<W, H>::sin_phi[y];
      const float cp = math::TrigLUT<W, H>::cos_phi[y];
      grid.set_row(y);
      walk_window_columns<W>(xc, window, [&](int x) {
        const math::Vector center(sp * math::TrigLUT<W, H>::cos_theta(x), cp,
                                  sp * math::TrigLUT<W, H>::sin_theta[x]);
        canvas(x, y) = pixel_shader(center, grid, x);
      });
    }
  }

  /**
   * @brief walk_grid() in the object frame of a turning object: each column's
   *        pixels look along its frame at the column's sweep time.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam PixelFn Callable (const Vector &, const ObjectColumn &,
   *         const SsaaGrid<W,H> &, int) -> Pixel.
   * @param canvas Destination canvas.
   * @param basis Per-column object frames of the frame's orientation.
   * @param pixel_shader Computes the premultiplied pixel from its object-space
   *        center, its column frame (`grid.at(column, i)` gives the object-space
   *        samples), the current row's subpixel grid, and the column.
   * @details Writes only the columns the canvas's TimeWindowScope admits.
   */
  template <int W, int H, typename PixelFn>
  HS_O3_FN HS_HOT_INLINE static void
  walk_object_grid(Canvas &canvas, const ObjectBasisTable<W, H> &basis,
                   PixelFn &&pixel_shader) {
    const auto &cr = begin_traversal<W, H>(canvas);
    const Spacetime::TimeWindow window = canvas.time_window();
    const auto xc = cr.x_clip();
    SsaaGrid<W, H> grid;
    for (int y = cr.render_y_start(); y < cr.render_y_end(); ++y) {
      const float sp = math::TrigLUT<W, H>::sin_phi[y];
      const float cp = math::TrigLUT<W, H>::cos_phi[y];
      grid.set_row(y);
      walk_window_columns<W>(xc, window, [&](int x) HS_HOT_INLINE {
        const ObjectColumn column = basis.column(x);
        canvas(x, y) = pixel_shader(column.direction(sp, cp), column, grid, x);
      });
    }
  }
};

} // namespace Scan
