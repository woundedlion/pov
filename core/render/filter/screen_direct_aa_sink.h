/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include <array>
#include <cstdint>

#include "core/render/filter/screen_anti_alias.h"
#include "core/render/canvas.h"
#include "core/engine/concepts.h"

/**
 * @file screen_direct_aa_sink.h
 * @brief Filter::Screen::DirectAntiAliasSink: terminal four-tap anti-alias sink
 * that writes the framebuffer directly, standing in for a whole Pipeline.
 */

namespace Filter {
namespace Screen {

/**
 * @brief Terminal four-tap anti-alias sink with direct framebuffer writes.
 * @details Stands in for `Pipeline<W, H, AntiAlias<W, H>>` when no downstream
 * filter is required, with the same tap order and q16 source-over blend.
 */
HS_O3_BEGIN
template <int W, int H> class DirectAntiAliasSink : public IsPipelineSink {
public:
  /// The sink runs in screen space.
  static constexpr bool is_2d = true;
  /// No world transformations need a pose table.
  static constexpr bool table_world_stages = true;
  static constexpr bool rigid_world_stages =
      true; ///< No world transformations.
  /// Output stays in its segment band.
  static constexpr bool any_crosses_segments = false;
  /// Never samples outside the band.
  static constexpr bool any_reads_outside_band = false;
  /// Splat taps land up to one pixel away.
  static constexpr int segment_margin = AntiAlias<W, H>::segment_margin;
  /// Equals segment_margin: a single stage.
  static constexpr int total_segment_margin = segment_margin;
  static constexpr bool any_2d_history = false; ///< No screen-space history.
  static constexpr bool any_3d_history = false; ///< No world-space history.
  /// Clip culling runs on raw geometry.
  static constexpr bool has_world_cull = false;
  /// Runs entirely in screen space.
  static constexpr bool has_world_stage = false;
  /// Writes the framebuffer through a cached base.
  static constexpr bool direct_raster_path = true;
  /// Accepts independently timed splat columns.
  static constexpr bool column_taps_ready = true;
  /// The splat writes directly to its destination columns.
  static constexpr bool column_taps_local = true;

  /** @brief This sink owns no arena storage. */
  void init_storage(Arena &) {}

  /** @brief Returns a world point without projection.
   * @param v Source point.
   * @return Unchanged world point. */
  math::Vector world_at(Canvas &, const math::Vector &v, float) const {
    return v;
  }

  /** @brief Projects a world point without writing framebuffer taps.
   * @param v World point.
   * @return Column and row. */
  math::PixelCoords probe(Canvas &, const math::Vector &v, float) const {
    return math::vector_to_pixel<W, H>(v);
  }

  /** @brief Plots a world point carrying an explicit frame fraction.
   * @param cv Target canvas.
   * @param v World point.
   * @param c Source color.
   * @param age Age register.
   * @param alpha Source opacity.
   * @param t Frame fraction.
   * @return Projected column. */
  float plot_at(Canvas &cv, const math::Vector &v, const ::Pixel &c, float age,
                float alpha, float t) {
    return plot_projected_at(cv, math::vector_to_pixel<W, H>(v), c, age, alpha,
                             t);
  }

  /** @brief Emits a projected sample through screen stages.
   * @param cv Frame context.
   * @param p Projected column and row.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction.
   * @return Projected column. */
  HS_HOT_INLINE float plot_projected_at(Canvas &cv, math::PixelCoords p,
                                        const ::Pixel &c, float age,
                                        float alpha, float t) {
    if (Spacetime::SamplingSurface<W>::needs_boundary_splat(p.x)) {
      AntiAlias<W, H> aa;
      auto pass = [&](float x, float y, const ::Pixel &nc, float nage,
                      float nalpha) HS_HOT_INLINE {
        plot(cv, static_cast<int>(x), static_cast<int>(y), nc, nage, nalpha);
      };
      aa.plot_boundary_at(p.x, p.y, c, age, alpha, t, pass);
    } else {
      plot(cv, p.x, p.y, c, age, alpha);
    }
    return p.x;
  }

  /** @brief Emits only one column of a projected splat.
   * @param cv Frame context.
   * @param p Projected column and row at the column's time.
   * @param column Destination column.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction.
   */
  HS_HOT_INLINE void plot_column_at(Canvas &cv, math::PixelCoords p, int column,
                                    const ::Pixel &c, float age, float alpha,
                                    [[maybe_unused]] float t) {
    auto pass = [&](float x, float y, const ::Pixel &nc, float nage,
                    float nalpha) HS_HOT_INLINE {
      plot(cv, static_cast<int>(x), static_cast<int>(y), nc, nage, nalpha);
    };
    AntiAlias<W, H>::column_taps(p.x, p.y, c, age, alpha, column, pass);
  }

  /** @brief Plots an already-transformed sample.
   * @param cv Frame context.
   * @param v Transformed point.
   * @param c,age,alpha Shading registers.
   * @param t Frame fraction.
   * @return Projected column. */
  float plot_transformed_at(Canvas &cv, const math::Vector &v, const ::Pixel &c,
                            float age, float alpha, float t) {
    return plot_at(cv, v, c, age, alpha, t);
  }

  /**
   * @brief Direct sinks contain no independently accessible filter stages.
   * @tparam T Requested stage type; any instantiation fails to compile.
   * @return Never returns.
   */
  template <typename T> T &get() {
    static_assert(!sizeof(T *),
                  "DirectAntiAliasSink contains no filter stages");
  }

  // Stage-level traits equal the folds, as Pipeline<> derives them.
  static_assert(crosses_segments == any_crosses_segments &&
                    reads_outside_band == any_reads_outside_band &&
                    segment_margin == total_segment_margin &&
                    has_history == (any_2d_history || any_3d_history),
                "DirectAntiAliasSink's stage-level traits contradict its "
                "pipeline folds");

  /**
   * @brief Caches the current frame's framebuffer and clip bounds.
   * @param cv Canvas about to be drawn; must be W x H.
   */
  HS_HOT_FLASH_MEMBER void prepare(Canvas &cv) {
    HS_CHECK(cv.width() == W && cv.height() == H,
             "DirectAntiAliasSink: framebuffer dimensions do not match");
    base = cv.data();
    const ClipRegion &cr = cv.clip();
    clip_stamp = cr;
    const ClipRegion::XClip xc = cr.x_clip();
    for (int x = 0; x < W; ++x)
      x_visible[x] = !xc.clipped(x);
    const int y_start = cr.render_y_start();
    const int y_end = cr.render_y_end();
    for (int y = 0; y < H; ++y)
      y_visible[y] = y >= y_start && y < y_end;
  }

  /**
   * @brief True when the cached framebuffer base and clip state still match @p cv.
   * @param cv Canvas the caller is about to draw into.
   * @details The base pointer alone repeats every other frame when the canvas
   * double-buffers, so the clip bounds are stamped alongside it.
   * @return True when no re-prepare is needed.
   */
  HS_HOT_FLASH_MEMBER bool prepared_for(Canvas &cv) const {
    return base == cv.data() && clip_stamp == cv.clip();
  }

  /**
   * @brief Splats one screen-space sample directly into the Canvas.
   * @param cv Target canvas; must be prepared_for().
   * @param x Column coordinate in pixels.
   * @param y Row coordinate in pixels.
   * @param c Source color.
   * @param age Temporal age channel (frames); ignored.
   * @param alpha Blend alpha in [0, 1].
   */
  void plot(Canvas &cv, float x, float y, const ::Pixel &c, float age,
            float alpha) {
    HS_AUDIT_CHECK(age >= 0.0f && alpha >= 0.0f);
    HS_AUDIT_CHECK(
        prepared_for(cv),
        "DirectAntiAliasSink: prepare current canvas before plotting");
    (void)age;
    (void)cv;

    HS_PLOT_STALL_START(aa_start);
    const SplatTaps t = splat_taps<W, H>(x, y);

    const bool x0_ok = x_visible[t.x0];
    const bool x1_ok = x_visible[t.x1];
    const bool y0_ok = t.y0_physical && y_visible[t.y0];
    const bool y1_ok = t.y1_physical && y_visible[t.y1];
    const uint8_t tap_mask = static_cast<uint8_t>(
        (y0_ok && x0_ok && t.v00 > SPLAT_TAP_CUTOFF) |
        ((y0_ok && x1_ok && t.v10 > SPLAT_TAP_CUTOFF) << 1) |
        ((y1_ok && x0_ok && t.v01 > SPLAT_TAP_CUTOFF) << 2) |
        ((y1_ok && x1_ok && t.v11 > SPLAT_TAP_CUTOFF) << 3));
    HS_PLOT_STALL_STOP(aa_weights, aa_start);

#ifdef HS_PROFILE_PLOT_RENDER_COUNTS
    const unsigned tap_count = static_cast<unsigned>(tap_mask & 0x01) +
                               static_cast<unsigned>((tap_mask >> 1) & 0x01) +
                               static_cast<unsigned>((tap_mask >> 2) & 0x01) +
                               static_cast<unsigned>((tap_mask >> 3) & 0x01);
    ++hs::g_plot_render_counts.aa_tap_masks[tap_count];
#endif

    HS_PLOT_STALL_START(blend_start);
    if (tap_mask == 0x0f) {
      HS_PLOT_RENDER_COUNT(interior_splats);
      blend_four(base + t.y0 * W, base + t.y1 * W, t.x0, t.x1, c, alpha, t.v00,
                 t.v10, t.v01, t.v11);
      HS_PLOT_STALL_STOP(framebuffer_blend, blend_start);
      return;
    }
    HS_PLOT_RENDER_COUNT(clip_boundary_splats);
    blend_masked(base, t.x0, t.x1, t.y0, t.y1, c, alpha, t.v00, t.v10, t.v01,
                 t.v11, tap_mask);
    HS_PLOT_STALL_STOP(framebuffer_blend, blend_start);
  }

  /**
   * @brief Integer-coordinate overload matching a filtered Pipeline.
   * @param cv Target canvas; must be prepared_for().
   * @param x Column in pixels.
   * @param y Row in pixels.
   * @param c Source color.
   * @param age Temporal age channel (frames); ignored.
   * @param alpha Blend alpha in [0, 1].
   */
  HS_HOT_INLINE void plot(Canvas &cv, int x, int y, const ::Pixel &c, float age,
                          float alpha) {
    if (y < 0 || y >= H) {
      plot(cv, static_cast<float>(x), static_cast<float>(y), c, age, alpha);
      return;
    }
    HS_AUDIT_CHECK(age >= 0.0f && alpha >= 0.0f);
    HS_AUDIT_CHECK(x >= -W && x < 2 * W);
    HS_AUDIT_CHECK(
        prepared_for(cv),
        "DirectAntiAliasSink: prepare current canvas before integer plotting");
    (void)age;
    (void)cv;
    const int column = math::fast_wrap(x, W);
    const bool visible = x_visible[column] && y_visible[y];
    HS_PLOT_RENDER_COUNT(integer_plots);
#ifdef HS_PROFILE_PLOT_RENDER_COUNTS
    ++hs::g_plot_render_counts.aa_tap_masks[visible ? 1 : 0];
#endif
    if (visible) {
      HS_PLOT_STALL_START(blend_start);
      blend_tap(base + y * W + column, c, frac_to_q16(alpha));
      HS_PLOT_STALL_STOP(framebuffer_blend, blend_start);
    }
  }

  /**
   * @brief Projects a world point, then applies the direct screen-space splat.
   * @param cv Target canvas; must be prepared_for().
   * @param v Unit world position.
   * @param c Source color.
   * @param age Temporal age channel (frames); ignored.
   * @param alpha Blend alpha in [0, 1].
   */
  void plot(Canvas &cv, const math::Vector &v, const ::Pixel &c, float age,
            float alpha) {
    HS_PLOT_STALL_START(projection_start);
    const math::PixelCoords p = math::vector_to_pixel<W, H>(v);
    HS_PLOT_STALL_STOP(projection, projection_start);
    plot(cv, p.x, p.y, c, age, alpha);
  }

  /**
   * @brief Trail flush (nothing to flush).
   * @tparam TrailFn ScreenTrailRef or WorldTrailRef.
   * @details Dependent-false guard: this sink carries no history.
   */
  template <typename TrailFn> void flush(Canvas &, const TrailFn &, float) {
    static_assert(
        !sizeof(TrailFn *),
        "Wrong flush() domain: DirectAntiAliasSink has no filter stages, so "
        "it carries no history and this overload emits nothing. Drop the "
        "flush() call, or use a Pipeline carrying the history stage it was "
        "meant for.");
  }
  /**
   * @brief Terminal-stage flush (nothing to flush).
   * @tparam T Unused; carries the dependent-false guard.
   */
  template <typename T = void> void flush(Canvas &, float) {
    static_assert(
        !sizeof(T *),
        "Wrong flush() domain: DirectAntiAliasSink has no filter stages, so "
        "it has no terminal stage and this overload emits nothing. Drop the "
        "flush() call, or use a Pipeline carrying Pixel::Feedback.");
  }

  /**
   * @brief Terminal clip-cull predicate forwarding.
   * @tparam Pred Predicate `bool(const Vector&, const Vector&, const Basis*)`.
   * @param a Edge start, unit world position.
   * @param b Edge end, unit world position.
   * @param planar_basis Basis of a planar edge, or null for a geodesic.
   * @param pred Clip-band test.
   * @return pred(a, b, planar_basis).
   */
  template <typename Pred>
  HS_HOT_FLASH_MEMBER bool
  could_intersect_clip(const math::Vector &a, const math::Vector &b,
                       const math::Basis *planar_basis, Pred &&pred) const {
    return pred(a, b, planar_basis);
  }

private:
  ::Pixel *base = nullptr;
  ClipRegion clip_stamp{};
  // Zero-init: a plot() before prepare() is a masked no-op, not a read of
  // indeterminate bytes through a null base.
  std::array<uint8_t, W> x_visible{};
  std::array<uint8_t, H> y_visible{};

  static __attribute__((always_inline)) void
  blend_four(::Pixel *row0, ::Pixel *row1, int x0, int x1, const ::Pixel &src,
             float alpha, float v00, float v10, float v01, float v11) {
    const uint16_t a00 = frac_to_q16(alpha * v00);
    const uint16_t a10 = frac_to_q16(alpha * v10);
    const uint16_t a01 = frac_to_q16(alpha * v01);
    const uint16_t a11 = frac_to_q16(alpha * v11);
    blend_tap(row0 + x0, src, a00);
    blend_tap(row0 + x1, src, a10);
    blend_tap(row1 + x0, src, a01);
    blend_tap(row1 + x1, src, a11);
  }

  HS_NOINLINE_NOCLONE static void blend_masked(::Pixel *base, int x0, int x1,
                                               int y0, int y1,
                                               const ::Pixel &src, float alpha,
                                               float v00, float v10, float v01,
                                               float v11, uint8_t tap_mask) {
    if (tap_mask & 0x01)
      blend_tap(base + y0 * W + x0, src, frac_to_q16(alpha * v00));
    if (tap_mask & 0x02)
      blend_tap(base + y0 * W + x1, src, frac_to_q16(alpha * v10));
    if (tap_mask & 0x04)
      blend_tap(base + y1 * W + x0, src, frac_to_q16(alpha * v01));
    if (tap_mask & 0x08)
      blend_tap(base + y1 * W + x1, src, frac_to_q16(alpha * v11));
  }

  static __attribute__((always_inline)) void
  blend_tap(::Pixel *dst, const ::Pixel &src, uint16_t alpha_q16) {
    *dst = dst->lerp16(src, alpha_q16);
  }
};
HS_O3_END

static_assert(PipelineFoldSurface<::Pipeline<8, 8>>);
static_assert(PipelineFoldSurface<::Pipeline<8, 8, AntiAlias<8, 8>>>);
static_assert(PipelineFoldSurface<PreparedTerminalFrame<::Pipeline<8, 8>>>);
static_assert(PipelineStorageSurface<::Pipeline<8, 8>>);
static_assert(PipelineStorageSurface<::Pipeline<8, 8, AntiAlias<8, 8>>>);
static_assert(PipelineStorageSurface<DirectAntiAliasSink<8, 8>>);
static_assert(PipelineFoldSurface<DirectAntiAliasSink<8, 8>>,
              "DirectAntiAliasSink stands in for a Pipeline<>, so it must "
              "declare every pipeline fold member itself");

/// The pipeline DirectAntiAliasSink stands in for.
using DirectAntiAliasReference = ::Pipeline<8, 8, AntiAlias<8, 8>>;
static_assert(
    DirectAntiAliasSink<8, 8>::any_crosses_segments ==
            DirectAntiAliasReference::any_crosses_segments &&
        DirectAntiAliasSink<8, 8>::any_reads_outside_band ==
            DirectAntiAliasReference::any_reads_outside_band &&
        DirectAntiAliasSink<8, 8>::segment_margin ==
            DirectAntiAliasReference::segment_margin &&
        DirectAntiAliasSink<8, 8>::total_segment_margin ==
            DirectAntiAliasReference::total_segment_margin &&
        DirectAntiAliasSink<8, 8>::any_2d_history ==
            DirectAntiAliasReference::any_2d_history &&
        DirectAntiAliasSink<8, 8>::any_3d_history ==
            DirectAntiAliasReference::any_3d_history &&
        DirectAntiAliasSink<8, 8>::has_world_cull ==
            DirectAntiAliasReference::has_world_cull &&
        DirectAntiAliasSink<8, 8>::has_world_stage ==
            DirectAntiAliasReference::has_world_stage &&
        DirectAntiAliasSink<8, 8>::world_transform_is_identity ==
            DirectAntiAliasReference::world_transform_is_identity &&
        DirectAntiAliasSink<8, 8>::column_taps_ready ==
            DirectAntiAliasReference::column_taps_ready &&
        DirectAntiAliasSink<8, 8>::column_taps_local ==
            DirectAntiAliasReference::column_taps_local &&
        DirectAntiAliasSink<8, 8>::rigid_world_stages ==
            DirectAntiAliasReference::rigid_world_stages &&
        DirectAntiAliasSink<8, 8>::table_world_stages ==
            DirectAntiAliasReference::table_world_stages &&
        DirectAntiAliasSink<8, 8>::has_temporal_motion ==
            DirectAntiAliasReference::has_temporal_motion,
    "DirectAntiAliasSink's folds differ from the pipeline it stands in for");

} // namespace Screen
} // namespace Filter
