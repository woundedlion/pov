/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file frame.h
 * @brief Feedback frame preparation and warp fields. */

#include "core/render/filter/pixel_feedback.h"

namespace Filter::Pixel {

template <int W, int H>
template <typename PassFnT>
inline HS_HOT_INLINE void Feedback<W, H>::plot(float x, float y,
                                               const ::Pixel &color, float age,
                                               float alpha, PassFnT &&pass) {
  constexpr bool pass_rounded =
      requires { pass.plot_rounded(0, 0, color, age, alpha); };
  const int floor = split_hold.held_floor;
  if constexpr (!pass_rounded) {
    if (floor == HALF) {
      pass(x, y, color, age, alpha);
      return;
    }
  }
  const int column = Filter::round_wrap_column<W>(x);
  const int arm = ColumnTime::arm_start(column);
  const int past = column - arm;
  const int row = Filter::round_row<H>(y);
  if (past >= floor && row >= 0 && row < H &&
      past >= split_hold.row_floor[row] &&
      plot_near_arm_end(column, arm, row, color, alpha)) [[unlikely]]
    return;
  if constexpr (pass_rounded)
    pass.plot_rounded(column, row, color, age, alpha);
  else
    pass(x, y, color, age, alpha);
}

template <int W, int H>
inline size_t Feedback<W, H>::uncached_scratch_bytes(int ds) {
  HS_CHECK(ds > 0 && W % ds == 0,
           "feedback downsample %d must be > 0 and divide width %d", ds, W);
  const int columns = W / ds;
  const SphereField field = field_for(ds);
  const int rings = field.ring_count();
  const PolarRings polar = polar_rings(field, rings);
  const size_t field_bytes = 2 * rings * columns * sizeof(int16_t) +
                             polar.rows() * columns * sizeof(CapOffset);
  const size_t retained = field_bytes +
                          H * (sizeof(RowGeometry) + sizeof(int16_t)) +
                          (keeps_filtered_row(ds) ? W * sizeof(::Pixel) : 0);
  const size_t populate = field.sample_count() * sizeof(WarpControl) +
                          polar.samples * sizeof(CapOffset);
  ArenaFootprint composite{retained};
  composite.add<SweepRow>(H);
  return std::max(field_bytes + populate, composite.bytes);
}

template <int W, int H>
inline HS_FLASH_MEMBER void Feedback<W, H>::init_storage(Arena &arena) {
  const int cap_cells =
      polar_rings(CACHE_FIELD, CACHE_FIELD.ring_count()).rows() * CACHE_COLUMNS;
  // no death case: the reserve covers every display geometry the cap rows admit
  HS_CHECK(cap_cells <= CACHE_CAP_CELLS,
           "feedback: %d polar cap cells exceed the %d reserved", cap_cells,
           CACHE_CAP_CELLS);
  // Projected from the same incremental-rotation positions populate() hands
  // out, so the per-frame offset subtracts them exactly.
  warp_cache.template init_storage<CACHE_CELLS>(
      arena, CACHE_FIELD, cap_cells,
      [](const math::Vector &position,
         const typename SphereField::Coordinates &point) {
        return lattice_origin(CACHE_FIELD, position, point);
      });
  fade_table.init_storage(arena);
}

HS_O3_BEGIN

template <int W, int H>
inline void Feedback<W, H>::flush(Canvas &cv, float alpha) {
  split_hold.require_unheld();
  if (clear_if_disabled(cv))
    return;
  ScratchScope scope(scratch_arena_a);
  FlushContext ctx = prepare_flush(cv, alpha, scope.get_arena());
  composite_frame(cv, ctx);
}

HS_O3_END

template <int W, int H>
inline bool Feedback<W, H>::clear_if_disabled(Canvas &cv) {
  if (enabled)
    return false;
  if (cv.keeps_stale_pixels())
    cv.clear_buffer();
  return true;
}

template <int W, int H>
inline HS_FLASH_MEMBER void Feedback<W, H>::flush_split(Canvas &cv,
                                                        float alpha) {
  split_hold.require_unheld();
  if (clear_if_disabled(cv))
    return;
  const size_t mark = scratch_arena_a.get_offset();
  FlushContext &ctx = *scratch_arena_a.make<FlushContext>(
      prepare_flush(cv, alpha, scratch_arena_a, true));
  split_hold.open();
  composite_frame(cv, ctx);
  if (split_hold.empty()) {
    scratch_arena_a.set_offset(mark);
    return;
  }
  split_hold.hold(ctx, mark);
}

template <int W, int H>
inline HS_FLASH_MEMBER void Feedback<W, H>::finish(Canvas &) {
  if (!split_hold.held)
    return;
  split_hold.check_alive();
  FlushContext &ctx = *split_hold.held;
  select_poles(ctx.frames.current, ctx.poles.current);
  {
    HS_PROFILE(feedback_forward);
    composite_pass(ctx, true);
  }
  split_hold.release();
}

HS_O3_BEGIN

template <int W, int H>
inline __attribute__((always_inline)) typename Feedback<W, H>::CoarseGrid
Feedback<W, H>::make_coarse_grid(const Canvas &cv) const {
  const int downsample = feedback_style->downsample;
  HS_CHECK(downsample > 0 && W % downsample == 0,
           "feedback downsample %d must be > 0 and divide width %d", downsample,
           W);
  HS_CHECK(cv.width() == W, "feedback canvas width %d must equal template W %d",
           cv.width(), W);
  HS_CHECK(cv.height() == H,
           "feedback canvas height %d must equal template H %d", cv.height(),
           H);
  const int columns = W / downsample;
  const SphereField field = field_for(downsample);
  const int rings = field.ring_count();
  return {downsample, field, columns, rings, polar_rings(field, rings)};
}

template <int W, int H>
inline __attribute__((always_inline)) typename Feedback<W, H>::RenderBand
Feedback<W, H>::make_render_band(const ClipRegion &clip,
                                 const CoarseGrid &grid) {
  RenderBand band{};
  band.y_begin = clip.render_y_start();
  band.y_end = clip.render_y_end();
  band.x_clip = clip.x_clip();

  band.field_y_begin = grid.field.ring_index_at_or_before(band.y_begin);
  band.field_y_end = grid.field.ring_index_at_or_after(band.y_end - 1);
  HS_CHECK(band.field_y_end >= band.field_y_begin,
           "feedback field band inverted: [%d,%d]", band.field_y_begin,
           band.field_y_end);

  if (band.x_clip.active) {
    band.coarse_columns_used[0] = true;
    for (int x = 0; x < W; ++x) {
      if (band.x_clip.clipped(x))
        continue;
      const int left = x / grid.downsample;
      const int right = (left + 1 < grid.columns) ? left + 1 : 0;
      band.coarse_columns_used[left] = true;
      band.coarse_columns_used[right] = true;
    }
  }
  return band;
}

template <int W, int H>
inline __attribute__((always_inline)) typename Feedback<W, H>::ColumnRuns
Feedback<W, H>::make_column_runs(const ClipRegion::XClip &clip,
                                 bool split_arms) {
  ColumnRuns runs{};
  const auto append = [&](int begin, int end) {
    if (split_arms && begin < HALF && end > HALF) {
      runs.items[runs.count++] = {begin, HALF};
      begin = HALF;
    }
    runs.items[runs.count++] = {begin, end};
  };
  if (!clip.active) {
    append(0, W);
  } else if (clip.wrap) {
    if (clip.re > 0)
      append(0, clip.re);
    if (clip.rs < W)
      append(clip.rs, W);
  } else {
    append(clip.rs, clip.re);
  }
  return runs;
}

template <int W, int H>
inline typename Feedback<W, H>::WarpCache::Key
Feedback<W, H>::warp_cache_key(const RenderBand &band) const {
  const Animation::NoiseParams *noise = feedback_style->noise;
  return {.space_fn = feedback_style->space_fn,
          .noise = noise,
          .noise_config = noise_config_key(noise),
          .amplitude = feedback_style->amplitude,
          .frequency = feedback_style->frequency,
          .speed = feedback_style->speed,
          .scale = feedback_style->scale,
          .time = noise ? noise->time : 0.0f,
          .field_y_begin = band.field_y_begin,
          .field_y_end = band.field_y_end,
          .column_time = !Spacetime::flat_surface()};
}

template <int W, int H>
inline __attribute__((always_inline)) typename Feedback<W, H>::WarpField
Feedback<W, H>::acquire_warp_field(Arena &scratch, const CoarseGrid &grid,
                                   const RenderBand &band, uint32_t frame,
                                   bool &reused, WarpField &prior) {
  const bool stock_transform =
      feedback_style->space_fn == &::Feedback::noise_warp ||
      feedback_style->space_fn == &::Feedback::melt_warp;
  const bool cacheable = warp_cache.ready() && !band.x_clip.active &&
                         grid.downsample == CACHE_DOWNSAMPLE && stock_transform;
  if (cacheable)
    warp_cache.check_storage_alive();

  WarpField uncached{};
  if (!cacheable) {
    HS_CHECK(uncached_scratch_bytes(grid.downsample) <=
                 scratch.get_capacity() - scratch.get_offset(),
             "uncached feedback needs more scratch: missing cache, custom "
             "SpaceFn, nondefault downsample, or x clip");
    const int cells = grid.field_rows * grid.columns;
    const int polar_cells = grid.polar.rows() * grid.columns;
    uncached.x_offsets = scratch.allocate_n<int16_t>(cells);
    uncached.y_offsets = scratch.allocate_n<int16_t>(cells);
    uncached.cell_caps =
        polar_cells > 0 ? scratch.allocate_n<CapOffset>(polar_cells) : nullptr;
  }

  const auto key = warp_cache_key(band);

  HS_PROFILE(feedback_populate);
  reused = cacheable;
  const bool next_frame = cacheable && frame == cached_frame + 1;
  if (cacheable)
    cached_frame = frame;
  const WarpField field = warp_cache.acquire(
      cacheable ? &key : nullptr, uncached,
      [&](const WarpField &warp) __attribute__((always_inline)) {
        reused = false;
        ScratchScope populate_scope(scratch);
        WarpControl *controls =
            scratch.allocate_n<WarpControl>(grid.field.sample_count());
        CapOffset *sample_caps =
            grid.polar.samples > 0
                ? scratch.allocate_n<CapOffset>(grid.polar.samples)
                : nullptr;
        populate_warp_field(grid, band, warp, controls, sample_caps);
      },
      &prior);
  if (!next_frame)
    prior = field;
  return field;
}

template <int W, int H>
inline __attribute__((always_inline)) void Feedback<W, H>::populate_warp_field(
    const CoarseGrid &grid, const RenderBand &band, const WarpField &warp,
    WarpControl *controls, CapOffset *sample_caps) {
  hs::SphericalField<WarpControl, W, H> compact(controls, grid.field);
  // The cached origins belong to the cached layout.
  const typename SphereField::Coordinates *origins =
      grid.downsample == CACHE_DOWNSAMPLE ? warp_cache.origins() : nullptr;
  if (origins)
    warp_cache.check_storage_alive();
  // noinline keeps the per-sample warp out of flash-resident prepare_flush.
  compact.populate(
      band.field_y_begin, band.field_y_end,
      [&](const math::Vector &position,
          const typename SphereField::Coordinates &point,
          int index) __attribute__((noinline)) {
        math::Vector distorted;
        {
          HS_PROFILE_DEEP(fb_pop_warp);
          distorted = feedback_style->space_fn(position, *feedback_style);
        }
        HS_PROFILE_DEEP(fb_pop_project);
        const PolarRings &polar = grid.polar;
        if (index < polar.north_samples || index >= polar.south_sample) {
          const bool south = index >= polar.south_sample;
          const CapPoint from = CapPlane::cap_point(position, south);
          const CapPoint to = CapPlane::cap_point(distorted, south);
          sample_caps[polar.slot(index)] =
              CapPlane::encode_cap(to.u - from.u, to.v - from.v);
        }
        const auto projected = grid.field.project(distorted);
        const auto origin = origins
                                ? origins[index]
                                : lattice_origin(grid.field, position, point);
        float x_offset = projected.x - origin.x;
        const float y_offset = projected.y - origin.y;
        x_offset = unwrap_near(x_offset, 0.0f, static_cast<float>(W));
        return WarpControl{static_cast<int16_t>(hs::clamp(x_offset * WARP_SCALE,
                                                          -32767.0f, 32767.0f)),
                           static_cast<int16_t>(hs::clamp(
                               y_offset * WARP_SCALE, -32767.0f, 32767.0f))};
      });

  {
    HS_PROFILE_DEEP(fb_pop_expand);
    constexpr float INVERSE_WARP_SCALE = 1.0f / WARP_SCALE;
    const bool column_time = !Spacetime::flat_surface();
    const float forward_limit =
        column_time ? WRAP_PERIOD * 0.25f : WRAP_PERIOD * 0.5f;
    auto ring = grid.field.ring(band.field_y_begin);
    for (int field_y = band.field_y_begin; field_y <= band.field_y_end;
         ++field_y, ring = grid.field.next_ring(ring)) {
      const bool pole_ring = is_pole_row(ring.y);
      for (int coarse_x = 0; coarse_x < grid.columns; ++coarse_x) {
        if (band.x_clip.active && !band.coarse_columns_used[coarse_x])
          continue;
        const int x = coarse_x * grid.downsample;
        const auto longitude = grid.field.longitude_bounded(ring, x);
        const WarpControl a = controls[longitude.left];
        const WarpControl b = controls[longitude.right];
        const float bx = unwrap_near(b.x, a.x, WRAP_PERIOD);
        const int index = field_y * grid.columns + coarse_x;
        // Seam correction can exceed both the int16_t range and the
        // single-step wrap range of `sample_bilinear_prev`.
        const float offset_x =
            unwrap_near(hs::lerp(static_cast<float>(a.x), bx, longitude.mix),
                        0.0f, WRAP_PERIOD);
        const float offset_y = hs::lerp(static_cast<float>(a.y),
                                        static_cast<float>(b.y), longitude.mix);
        const float scale =
            column_time
                ? ColumnTime::elapsed_scale(offset_x * INVERSE_WARP_SCALE)
                : 1.0f;
        warp.x_offsets[index] = static_cast<int16_t>(
            hs::clamp(offset_x * scale, -WRAP_PERIOD * 0.5f, forward_limit));
        warp.y_offsets[index] = static_cast<int16_t>(
            hs::clamp(offset_y * scale, -32767.0f, 32767.0f));
        if (field_y < grid.polar.north_rings ||
            field_y >= grid.polar.south_ring) {
          const CapOffset da = sample_caps[grid.polar.slot(longitude.left)];
          const CapOffset db = sample_caps[grid.polar.slot(longitude.right)];
          CapOffset cap = CapPlane::lerp_offset(da, db, longitude.mix);
          if (column_time && !pole_ring)
            cap = CapPlane::scale_offset(cap, scale);
          warp.cell_caps[grid.polar.row(field_y) * grid.columns + coarse_x] =
              cap;
        }
      }
    }
  }
}

template <int W, int H>
inline HS_HOT_FLASH_MEMBER typename Feedback<W, H>::FlushContext
Feedback<W, H>::prepare_flush(Canvas &cv, float alpha, Arena &scratch,
                              bool split) {
  const Animation::NoiseParams *bound = feedback_style->noise;
  HS_CHECK(!bound || (bound->amplitude == feedback_style->amplitude &&
                      bound->frequency == feedback_style->frequency &&
                      bound->speed == feedback_style->speed &&
                      bound->scale == feedback_style->scale),
           "feedback style scalars never reached the bound NoiseParams; call "
           "Style::sync_noise() after changing them");

  FlushContext ctx{{make_coarse_grid(cv)}};
  const CoarseGrid &grid = ctx.geometry.grid;
  ctx.geometry.band = make_render_band(cv.clip(), grid);
  const RenderBand &band = ctx.geometry.band;
  ctx.color.column_time = !Spacetime::flat_surface();
  const bool clipped = band.x_clip.active || band.y_begin > 0 || band.y_end < H;
  const bool use_history = ctx.color.column_time && cv.keeps_stale_pixels() &&
                           alpha >= 1.0f && !clipped;
  const bool hue_fade = feedback_style->color_fn == &::Feedback::hue_fade;
  if (!use_history && hue_fade) {
    HS_PROFILE(feedback_litscan);
    if (!any_pixel_lit(cv))
      return ctx;
  }

  bool reused = false;
  WarpField prior{};
  ctx.geometry.end =
      acquire_warp_field(scratch, grid, band, cv.frame_number(), reused, prior);
  ctx.geometry.warp = ctx.geometry.end;
  ctx.frames.filtered_row =
      (!band.x_clip.active && keeps_filtered_row(grid.downsample))
          ? scratch.allocate_n<::Pixel>(W)
          : nullptr;

  const float fade = feedback_style->fade;
  ctx.color.fade = fade;
  ctx.color.alpha = alpha;
  feedback_style->sync_hue();
  if (ctx.color.column_time && prior.x_offsets != ctx.geometry.end.x_offsets) {
    blend_lit_times(grid, band, ctx.geometry.end, prior);
    ctx.geometry.warp = prior;
  }
  if (ctx.color.column_time)
    ctx.color.fades = fade_table.acquire(*feedback_style, scratch);
  ctx.color.black_skips = hue_fade;
  if (grid.polar.rows() > 0 && !math::TrigLUT<W, H>::initialized)
    math::TrigLUT<W, H>::init();
  ctx.frames.previous = cv.prev_data();
  ctx.frames.current = cv.data();
  select_poles(ctx.frames.previous, ctx.poles.previous);
  ctx.geometry.runs = make_column_runs(band.x_clip, ctx.color.column_time);
  RowGeometry *rows = scratch.allocate_n<RowGeometry>(H);
  describe_rows(ctx, feedback_style->pole_half_res, rows);
  ctx.geometry.rows = rows;
  if (use_history) {
    ctx.frames.back = ctx.frames.current;
    select_poles(ctx.frames.back, ctx.poles.back);
    const auto measure = [&](int16_t *reach) __attribute__((always_inline)) {
      measure_reach(grid, ctx.geometry.warp, ctx.geometry.end, rows, reach);
    };
    if (reused) {
      ctx.frames.reach = warp_cache.reach(measure);
    } else {
      int16_t *reach = scratch.allocate_n<int16_t>(H);
      measure(reach);
      ctx.frames.reach = reach;
    }
    if (split) {
      ctx.coverage.cover = scratch.allocate_n<uint16_t>(COVER_SLOTS);
      std::memset(ctx.coverage.cover, 0, COVER_SLOTS * sizeof(uint16_t));
      ctx.coverage.ahead_span = scratch.allocate_n<AheadSpan>(H);
      for (int y = 0; y < H; ++y)
        ctx.coverage.ahead_span[y] = {static_cast<int16_t>(HALF), -1};
    }
  }

  const bool hue_identity =
      ctx.color.column_time
          ? feedback_style->hue_shift == 0.0f || fade == 0.0f || fade == 1.0f
          : feedback_style->hue_ca == 1.0f && feedback_style->hue_sa == 0.0f;
  if (hue_fade && !hue_identity) {
    ::Feedback::scale_hue_matrix(feedback_style->hue_k, fade, ctx.color.hue_k);
    ctx.color.mode = FlushMode::HUE;
  } else {
    ctx.color.mode = hue_fade ? FlushMode::PLAIN : FlushMode::GENERAL;
  }
  return ctx;
}

template <int W, int H>
inline HS_HOT_FLASH_MEMBER void
Feedback<W, H>::blend_lit_times(const CoarseGrid &grid, const RenderBand &band,
                                const WarpField &now, const WarpField &prior) {
  for (int field_y = band.field_y_begin; field_y <= band.field_y_end;
       ++field_y) {
    const bool polar =
        field_y < grid.polar.north_rings || field_y >= grid.polar.south_ring;
    for (int cx = 0; cx < grid.columns; ++cx) {
      const int column = cx * grid.downsample;
      const float lag = 1.0f - (column - ColumnTime::arm_start(column)) *
                                   ColumnTime::INVERSE_HALF;
      const int i = field_y * grid.columns + cx;
      const float x = now.x_offsets[i];
      const float from =
          unwrap_near(static_cast<float>(prior.x_offsets[i]), x, WRAP_PERIOD);
      prior.x_offsets[i] = static_cast<int16_t>(
          hs::clamp(unwrap_near(x + lag * (from - x), 0.0f, WRAP_PERIOD),
                    -WRAP_PERIOD * 0.5f, WRAP_PERIOD * 0.25f));
      prior.y_offsets[i] = static_cast<int16_t>(
          now.y_offsets[i] + lag * (prior.y_offsets[i] - now.y_offsets[i]));
      if (polar) {
        const int cell = grid.polar.row(field_y) * grid.columns + cx;
        prior.cell_caps[cell] = CapPlane::lerp_offset(
            now.cell_caps[cell], prior.cell_caps[cell], lag);
      }
    }
  }
}

template <int W, int H>
inline HS_FLASH_MEMBER void
Feedback<W, H>::describe_rows(const FlushContext &ctx, float pole_half_res,
                              RowGeometry *rows) {
  const CoarseGrid &grid = ctx.geometry.grid;
  const RenderBand &band = ctx.geometry.band;
  const PolarRings &polar = grid.polar;
  const bool opaque = ctx.color.alpha >= 1.0f;
  const float half_res_sine = half_res_limit(pole_half_res);
  std::memset(rows, 0, H * sizeof(RowGeometry));
  int field_y0 = band.field_y_begin;
  int field_y1 = field_y0 + (field_y0 < band.field_y_end ? 1 : 0);
  auto ring0 = grid.field.ring(field_y0);
  auto ring1 = field_y1 > field_y0 ? grid.field.next_ring(ring0) : ring0;
  int window_base = 0;
  int cover_base = 0;
  for (int y = band.y_begin; y < band.y_end; ++y) {
    while (y > ring1.y && field_y1 < band.field_y_end) {
      field_y0 = field_y1;
      ring0 = ring1;
      ++field_y1;
      ring1 = grid.field.next_ring(ring1);
    }
    // no death case: the ring chain ends on the band's last row
    HS_CHECK(y <= ring1.y, "feedback warp row %d past last control row %d", y,
             ring1.y);
    RowGeometry &g = rows[y];
    g.field_y0 = static_cast<int16_t>(field_y0);
    g.field_y1 = static_cast<int16_t>(field_y1);
    const int height = ring1.y - ring0.y;
    g.wy1 = height > 0 ? static_cast<float>(y - ring0.y) / height : 0.0f;
    g.polar = field_y1 < polar.north_rings || field_y0 >= polar.south_ring;
    g.north = field_y1 < polar.north_rings;
    g.pole = is_pole_row(y);
    g.infill = !band.x_clip.active && filtered_infill(grid, y);
    // The pair expansion needs plain stores, and a longitude-filtered row
    // is reconstructed at its footprint already.
    g.pairs = opaque && !g.infill && !g.pole &&
              SphereField::latitude_sine(y) < half_res_sine;
    const int width = g.infill ? grid.field.longitude_filter_width(y) : 1;
    // no death case: the bound widens longitude_filter_width()
    HS_CHECK(width <= filter_window_bound(y),
             "feedback infill row %d filter width %d exceeds its bound %d", y,
             width, filter_window_bound(y));
    g.reach = static_cast<uint8_t>(g.infill ? width / 2 : g.pairs ? 2 : 0);
    g.window_base = static_cast<int16_t>(window_base);
    window_base += 2 * finish_window(g);
    g.wide = SphereField::latitude_sine(y) < POLAR_TARGET_SINE;
    g.cover_base = static_cast<uint16_t>(cover_base);
    cover_base += 2 * cover_columns(g);
  }
  // no death case: CAP_EXTENT bounds every display geometry's wide rows
  HS_CHECK(cover_base <= COVER_SLOTS, "feedback coverage needs %d slots of %d",
           cover_base, COVER_SLOTS);
}

HS_O3_END

} // namespace Filter::Pixel
