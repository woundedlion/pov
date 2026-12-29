/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief White-box access to Filter::Pixel::Feedback for filter tests. */

#include "tests/filter/context.h"

namespace hs_test {

/** @brief Test access to Filter::Pixel::Feedback internals, and the
 *         Feedback cases that need it. */
struct FeedbackWhiteBox {
  /** @brief Full uncached composites fit the advertised device-resolution budget. */
  static void test_uncached_begin_frame_budget() {
    constexpr int W = 288, H = 144;
    using Feedback = Filter::Pixel::Feedback<W, H>;
    const ScopedTemporalSampling sampling(true);
    for (int downsample : {2, 4, 8, 16}) {
      const size_t uncached = Feedback::uncached_scratch_bytes(downsample);
      const size_t bytes = uncached + Feedback::FadeTable::BYTES;
      constexpr size_t ALIGNMENT = alignof(std::max_align_t);
      const size_t PERSISTENT_BYTES =
          (GLOBAL_ARENA_SIZE - bytes - DEFAULT_SCRATCH_B_SIZE) / ALIGNMENT *
          ALIGNMENT;
      const ScopedArenaSplit split(PERSISTENT_BYTES, bytes,
                                   DEFAULT_SCRATCH_B_SIZE);
      ScratchScope persistent_scope(persistent_arena);
      StubEffect effect(W, H, {.replaces_frame = true});
      auto style = filter_tests::unity_feedback_style(downsample);
      style.space_fn = [](const math::Vector &v, const ::Feedback::Style &) {
        return math::Vector(v.z, v.y, -v.x);
      };
      Pipeline<W, H, Feedback> pipeline{Feedback(style)};
      filter_tests::publish_solid(effect, Pixel(12000, 24000, 36000));
      filter_tests::publish_solid(effect, Pixel(12000, 24000, 36000));
      Canvas canvas(effect);
      HS_EXPECT_TRUE(canvas.keeps_stale_pixels());
      pipeline.begin_frame(canvas, 1.0f);
      HS_EXPECT_TRUE(canvas(8, 8).r > 0);
      HS_EXPECT_LE(uncached, scratch_arena_a.get_high_water_mark());
    }
  }

  /** @brief Uncached coarse fields fit their advertised scratch budget. */
  static void test_uncached_scratch_budget() {
    constexpr int W = 32, H = 32;
    using Feedback = Filter::Pixel::Feedback<W, H>;
    for (bool temporal : {false, true}) {
      const ScopedTemporalSampling sampling(temporal);
      ScratchScope persistent_scope(persistent_arena);
      StubEffect effect(W, H, {.replaces_frame = true});
      auto style = filter_tests::unity_feedback_style(W / 2);
      Feedback feedback(style);
      feedback.fade_table.init_storage(persistent_arena);
      const size_t bytes = Feedback::uncached_scratch_bytes(style.downsample);
      std::vector<uint8_t> storage(bytes);
      Arena scratch(storage.data(), storage.size());
      {
        Canvas canvas(effect);
        canvas(8, 8) = Pixel(12000, 24000, 36000);
      }
      effect.advance_display();
      Canvas canvas(effect);
      const auto ctx = feedback.prepare_flush(canvas, 1.0f, scratch);
      HS_EXPECT_TRUE(ctx.geometry.rows != nullptr);
      if (temporal)
        HS_EXPECT_TRUE(ctx.frames.reach != nullptr);
    }
  }

  /** @brief Cartesian composite and finish agree at the arm cut. */
  static void test_cartesian_cut_roundoff() {
    constexpr int W = 288, H = 16, X = 143, Y = 8, DOWNSAMPLE = 4;
    static_assert((X % DOWNSAMPLE) * 4 == DOWNSAMPLE * 3);
    using Feedback = Filter::Pixel::Feedback<W, H>;
    ::Feedback::Style style{};
    Feedback feedback(style);
    typename Feedback::FlushContext ctx{
        {{DOWNSAMPLE,
          typename Feedback::SphereField{DOWNSAMPLE},
          W / DOWNSAMPLE,
          0,
          {}}}};
    std::array<typename Feedback::RowGeometry, H> rows{};
    std::array<typename Feedback::AheadSpan, H> spans{};
    std::array<uint16_t, W * H> cover{};
    std::array<Pixel, W> output{};
    rows[Y].wide = true;
    ctx.geometry.rows = rows.data();
    ctx.coverage.ahead_span = spans.data();
    ctx.coverage.cover = cover.data();
    ctx.color.alpha = 1.0f;
    // dx = 0.2 + slope * 0.75 lands about 5e-6 left of the arm's last column.
    const typename Feedback::CellOffsets offsets{0.2f, -0.200005f / 0.75f, 0.0f,
                                                 0.0f};
    feedback.composite_resolved_cell(ctx, nullptr, output.data(), X, X + 1, Y,
                                     X % DOWNSAMPLE, 1, 0.0f, offsets, true);
    const int slot = feedback.cover_slot(rows[Y], 0, X);
    HS_EXPECT_TRUE((cover[slot] & Feedback::AHEAD_BIT) != 0);
    typename Feedback::SweepRow sweep{};
    sweep.cell_cx[0] = X / DOWNSAMPLE;
    sweep.cell[0].offsets = offsets;
    const auto lane = feedback.sweep_lane(ctx, rows[Y], Y, X, sweep);
    HS_EXPECT_TRUE(lane.side == Feedback::Side::AHEAD);
    HS_EXPECT_EQ(lane.read.x, static_cast<float>(X));
  }

  /** @brief Column-time warp blending interpolates lag and caps forward offsets. */
  static void test_blended_warp_caps_and_interpolates_offsets() {
    constexpr int W = 288, H = 32, DOWNSAMPLE = 8, COLUMNS = W / DOWNSAMPLE;
    using Feedback = Filter::Pixel::Feedback<W, H>;
    constexpr int16_t FORWARD = Feedback::WRAP_PERIOD * 0.25f;
    constexpr int16_t BACKWARD = -Feedback::WRAP_PERIOD * 0.5f;
    const Feedback::CoarseGrid grid{DOWNSAMPLE,
                                    Feedback::SphereField{DOWNSAMPLE},
                                    COLUMNS,
                                    1,
                                    {0, 0, 1, 0, 0, 1}};
    const Feedback::RenderBand band{};
    std::array<int16_t, COLUMNS> prior_x, now_x, prior_y{}, now_y{};
    prior_x.fill(FORWARD);
    now_x.fill(BACKWARD);
    now_y.fill(64);
    Feedback::blend_lit_times(grid, band, {now_x.data(), now_y.data(), nullptr},
                              {prior_x.data(), prior_y.data(), nullptr});
    for (int16_t x : prior_x)
      HS_EXPECT_EQ(x, FORWARD);
    HS_EXPECT_EQ(prior_y[0], 0);
    HS_EXPECT_EQ(prior_y[COLUMNS / 4], 32);
    HS_EXPECT_EQ(prior_y[COLUMNS / 2], 0);
  }

  /** @brief Backward warps scale to their elapsed time and saturate half a turn
   *         behind the target. */
  static void test_backward_warp_saturates_at_half_turn() {
    constexpr int W = 288, H = 32;
    using Feedback = Filter::Pixel::Feedback<W, H>;
    const ScopedTemporalSampling sampling(true);
    for (const auto &[shift, expected] :
         {std::pair{28.8f, -36.0f}, std::pair{108.0f, -144.0f}}) {
      HS_CONTEXT("backward columns", static_cast<int>(shift));
      ScopedArenaSplit split(1u << 20, 1u << 18, DEFAULT_SCRATCH_B_SIZE);
      StubEffect effect(W, H, pipeline_config<Pipeline<W, H, Feedback>>());
      ::Feedback::Style style{};
      style.scale = shift * math::TWO_PI_F / W;
      style.space_fn = [](const math::Vector &v,
                          const ::Feedback::Style &params) {
        const math::Spherical point(v);
        return math::Vector(
            math::Spherical(point.theta - params.scale, point.phi));
      };
      Feedback feedback(style);
      filter_tests::publish_solid(effect, Pixel(12000, 24000, 36000));
      Canvas canvas(effect);
      ScratchScope scope(scratch_arena_a);
      const auto ctx = feedback.prepare_flush(canvas, 1.0f, scope.get_arena());
      const auto &grid = ctx.geometry.grid;
      const int16_t *offsets = ctx.geometry.end.x_offsets;
      HS_EXPECT_TRUE(offsets != nullptr);
      if (!offsets)
        return;
      int nodes = 0;
      for (int y = grid.polar.north_rings; y < grid.polar.south_ring; ++y)
        for (int x = 0; x < grid.columns; ++x, ++nodes)
          HS_EXPECT_NEAR(offsets[y * grid.columns + x] / Feedback::WARP_SCALE,
                         expected, 0.5f);
      HS_EXPECT_GT(nodes, 0);
    }
  }

  /** @brief A saturated forward offset holds its infill neighbors on physical-cap rows. */
  static void test_saturated_offset_holds_infill() {
    constexpr int W = 96, H = 20, HALF = W / 2;
    using Feedback = Filter::Pixel::Feedback<W, H>;
    math::init_geometry_luts<W, H>();
    ::Feedback::Style style{};
    Feedback feedback(style);
    StubEffect effect(W, H);
    Canvas canvas(effect);
    const auto grid = feedback.make_coarse_grid(canvas);
    const auto band = feedback.make_render_band(canvas.clip(), grid);
    Feedback::FlushContext ctx{{grid, band}};
    std::array<Feedback::RowGeometry, H> rows{};
    std::array<Feedback::AheadSpan, H> spans;
    spans.fill({HALF, -1});
    std::array<uint16_t, Feedback::COVER_SLOTS> cover{};
    std::array<Pixel, W> output{};
    feedback.describe_rows(ctx, 0.0f, rows.data());
    ctx.geometry.rows = rows.data();
    ctx.coverage.ahead_span = spans.data();
    ctx.coverage.cover = cover.data();
    ctx.color.alpha = 1.0f;
    const Feedback::CellOffsets offsets{W * 0.25f, 0.0f, 0.0f, 0.0f};
    for (int y : {3, H - 4}) {
      HS_EXPECT_TRUE(rows[y].infill);
      HS_EXPECT_FALSE(rows[y].wide);
      HS_EXPECT_EQ(rows[y].reach, 1);
      for (int arm : {0, HALF}) {
        const int x = arm + HALF / 2 - 1;
        feedback.composite_resolved_cell(ctx, nullptr, output.data(), x, x + 1,
                                         y, x % grid.downsample, 1, 0.0f,
                                         offsets, true);
        const int neighbor = feedback.cover_slot(rows[y], arm, x - 1);
        HS_EXPECT_GE(neighbor, 0);
        if (neighbor >= 0)
          HS_EXPECT_EQ(cover[neighbor], Feedback::TRANSMITTANCE_BITS);
      }
    }
  }

  /** @brief A cached warp field acquired after frames without a cached
   *  acquisition is not blended with the field from before the gap. */
  static void test_warp_blend_skips_after_gap() {
    constexpr int W = 64, H = 64;
    using Feedback = Filter::Pixel::Feedback<W, H>;
    const ScopedTemporalSampling sampling(true);
    ScratchScope persistent_scope(persistent_arena);
    StubEffect effect(W, H);
    Animation::NoiseParams noise;
    noise.set_seed(7);
    ::Feedback::Style style = ::Feedback::Style::LooseWormhole();
    style.noise = &noise;
    style.sync_noise();
    Feedback feedback(style);
    feedback.init_storage(persistent_arena);
    // One canvas; when flushed at a noise time, reports whether its lit-time
    // warp starts from a prior field.
    auto frame = [&](bool flush, float time) {
      bool blended = false;
      {
        Canvas canvas(effect);
        if (flush) {
          noise.time = time;
          ScratchScope scope(scratch_arena_a);
          const auto ctx =
              feedback.prepare_flush(canvas, 1.0f, scope.get_arena());
          HS_EXPECT_TRUE(holds(feedback, canvas));
          blended = ctx.geometry.warp.x_offsets != ctx.geometry.end.x_offsets;
        }
        canvas(W / 2, H / 2) = Pixel(40000, 40000, 40000);
      }
      effect.advance_display();
      return blended;
    };
    frame(false, 0.0f);
    HS_EXPECT_FALSE(frame(true, 1.0f));
    HS_EXPECT_TRUE(frame(true, 2.0f));
    frame(false, 0.0f);
    frame(false, 0.0f);
    HS_EXPECT_FALSE(frame(true, 5.0f));
    HS_EXPECT_TRUE(frame(true, 6.0f));
  }

  /** @brief Pixels whose composite differs from one reading its stale frame
   *         from an untouched copy.
   *  @tparam W Feedback width.
   *  @tparam H Feedback height.
   *  @param feedback Filter under test.
   *  @param canvas Canvas over a frame two back, at full opacity.
   *  @return The differing pixels' count, and whether the stale frame shapes
   *          the composite at all. */
  template <int W, int H>
  static std::pair<int, bool>
  stale_frame_mismatches(Filter::Pixel::Feedback<W, H> &feedback,
                         Canvas &canvas) {
    ScratchScope scope(scratch_arena_a);
    auto ctx = feedback.prepare_flush(canvas, 1.0f, scope.get_arena());
    HS_EXPECT_TRUE(ctx.frames.back != nullptr);
    if (!ctx.frames.back)
      return {0, false};
    Pixel *current = ctx.frames.current;
    const std::vector<Pixel> stale(current, current + W * H);
    auto composite = [&](const Pixel *back) {
      std::copy(stale.begin(), stale.end(), current);
      ctx.frames.back = back;
      feedback.composite_frame(canvas, ctx);
      return std::vector<Pixel>(current, current + W * H);
    };
    const std::vector<Pixel> in_place = composite(current);
    const std::vector<Pixel> oracle = composite(stale.data());
    const std::vector<Pixel> black(W * H, Pixel(0, 0, 0));
    const bool reads_stale = composite(black.data()) != oracle;
    int mismatches = 0;
    for (int i = 0; i < W * H; ++i)
      mismatches += !(in_place[i] == oracle[i]);
    return {mismatches, reads_stale};
  }

  /** @brief Fills the stale and previous frames with distinct ramps.
   *  @param effect Effect whose next canvas holds the stale frame. */
  static void draw_stale_history(Effect &effect) {
    for (int frame = 0; frame < 2; ++frame) {
      {
        Canvas canvas(effect);
        for (int y = 0; y < canvas.height(); ++y)
          for (int x = 0; x < canvas.width(); ++x)
            canvas(x, y) = frame == 0
                               ? Pixel(5000 + 150 * x, 7000 + 60 * y, 9000)
                               : Pixel(40000 - 100 * x, 20000, 30000 - 90 * y);
      }
      effect.advance_display();
    }
  }

  /** @brief A short row's lanes reading far behind their cut composite from
   *         the stale frame, not the composite this frame wrote over it. */
  static void test_short_row_behind_reads_see_stale_frame() {
    constexpr int W = 288, H = 144, DOWNSAMPLE = 8;
    using Feedback = Filter::Pixel::Feedback<W, H>;
    const ScopedTemporalSampling sampling(true);
    ScopedArenaSplit split(1u << 20, 1u << 18, DEFAULT_SCRATCH_B_SIZE);
    ScratchScope persistent_scope(persistent_arena);
    StubEffect effect(W, H, pipeline_config<Pipeline<W, H, Feedback>>());
    ::Feedback::Style style{};
    style.noise = nullptr;
    style.downsample = DOWNSAMPLE;
    // Nodes of each arm's first cell on one ring near the equator read
    // 0.9 of an arm behind once scaled to their elapsed time.
    style.space_fn = [](const math::Vector &v, const ::Feedback::Style &) {
      const math::Spherical point(v);
      const float column = math::vector_to_column<W>(v);
      const float past = fmodf(column + 0.25f, W / 2.0f);
      const bool ring = fabsf(point.phi - 0.5f * math::PI_F) < 0.03f;
      const float shift =
          ring && past < DOWNSAMPLE + 0.5f ? -0.9f / 1.9f * math::PI_F : 0.0f;
      return math::Vector(math::Spherical(point.theta + shift, point.phi));
    };
    Feedback feedback(style);
    feedback.init_storage(persistent_arena);
    draw_stale_history(effect);
    Canvas canvas(effect);
    const auto [mismatches, reads_stale] =
        stale_frame_mismatches(feedback, canvas);
    HS_EXPECT_TRUE(reads_stale);
    HS_EXPECT_EQ(mismatches, 0);
  }

  /** @brief A stock wormhole warp's lanes behind their cut composite from
   *         the stale frame. */
  static void test_stock_warp_behind_reads_see_stale_frame() {
    constexpr int W = 288, H = 144;
    using Feedback = Filter::Pixel::Feedback<W, H>;
    const ScopedTemporalSampling sampling(true);
    ScratchScope persistent_scope(persistent_arena);
    StubEffect effect(W, H, pipeline_config<Pipeline<W, H, Feedback>>());
    Animation::NoiseParams noise;
    noise.set_seed(2);
    noise.time = 100.0f;
    ::Feedback::Style style = ::Feedback::Style::LooseWormhole();
    style.noise = &noise;
    style.sync_noise();
    Feedback feedback(style);
    feedback.init_storage(persistent_arena);
    draw_stale_history(effect);
    Canvas canvas(effect);
    const auto [mismatches, reads_stale] =
        stale_frame_mismatches(feedback, canvas);
    HS_EXPECT_TRUE(reads_stale);
    HS_EXPECT_EQ(mismatches, 0);
  }

  /** @brief Whether the warp cache holds the canvas's current band.
   *  @tparam W Feedback width.
   *  @tparam H Feedback height.
   *  @param feedback Filter under test.
   *  @param canvas Canvas whose clip selects the band.
   *  @return True on a cache hit. */
  template <int W, int H>
  static bool holds(const Filter::Pixel::Feedback<W, H> &feedback,
                    const Canvas &canvas) {
    const auto grid = feedback.make_coarse_grid(canvas);
    const auto band = feedback.make_render_band(canvas.clip(), grid);
    return feedback.warp_cache.holds(feedback.warp_cache_key(band));
  }
  /** @brief Warp cache fill count.
   *  @tparam W Feedback width.
   *  @tparam H Feedback height.
   *  @param feedback Filter under test.
   *  @return Cache population calls observed so far. */
  template <int W, int H>
  static size_t fills(const Filter::Pixel::Feedback<W, H> &feedback) {
    return feedback.warp_cache.cached_fills;
  }
  /** @brief Expands a half-resolution row in place over a clipped column span.
   *  @tparam W Feedback width.
   *  @tparam H Feedback height.
   *  @param output Row of @p W pixels expanded in place.
   *  @param begin First rendered column.
   *  @param end Column one past the last rendered one; less than @p begin for
   *         a span that wraps the seam. */
  template <int W, int H>
  static void expand_clipped_row(Pixel *output, int begin, int end) {
    using Feedback = Filter::Pixel::Feedback<W, H>;
    typename Feedback::FlushContext ctx{
        {{1, typename Feedback::SphereField{1}, 0, 0, {}}}};
    ctx.color.column_time = true;
    if (begin > end) {
      ctx.geometry.runs.items[0] = {0, end};
      ctx.geometry.runs.items[1] = {begin, W};
      ctx.geometry.runs.count = 2;
    } else {
      ctx.geometry.runs.items[0] = {begin, end};
      ctx.geometry.runs.count = 1;
    }
    ctx.frames.previous = output;
    Feedback::expand_half_res_row(ctx, output, 0);
  }
  /** @brief The coverage slot of a held pixel.
   *  @tparam W Feedback width.
   *  @tparam H Feedback height.
   *  @param feedback Filter under test.
   *  @param y Pixel row.
   *  @param x Pixel column.
   *  @return The slot, or -1 for an unheld pixel. */
  template <int W, int H>
  static int held_slot(const Filter::Pixel::Feedback<W, H> &feedback, int y,
                       int x) {
    using Feedback = Filter::Pixel::Feedback<W, H>;
    if (!feedback.split_hold.held)
      return -1;
    const int slot = feedback.cover_slot(
        feedback.split_hold.held->geometry.rows[y], x < W / 2 ? 0 : W / 2, x);
    return slot >= 0 && (feedback.split_hold.held->coverage.cover[slot] &
                         Feedback::TRANSMITTANCE_BITS) != 0
               ? slot
               : -1;
  }
  /** @brief Held pixels a split frame's taps reached.
   *  @tparam W Feedback width.
   *  @tparam H Feedback height.
   *  @param feedback Filter under test.
   *  @return Count of reached held pixels. */
  template <int W, int H>
  static int covered(const Filter::Pixel::Feedback<W, H> &feedback) {
    using Feedback = Filter::Pixel::Feedback<W, H>;
    if (!feedback.split_hold.held)
      return 0;
    int count = 0;
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x) {
        const int slot = held_slot(feedback, y, x);
        count += slot >= 0 &&
                 (feedback.split_hold.held->coverage.cover[slot] &
                  Feedback::TRANSMITTANCE_BITS) != Feedback::TRANSMITTANCE_BITS;
      }
    return count;
  }
  /** @brief Replaces the part of each held pixel's composite the previous
   *  frames supplied with a given frame beneath its coverage, and releases
   *  the frame.
   *  @tparam W Feedback width.
   *  @tparam H Feedback height.
   *  @param feedback Filter holding the split frame.
   *  @param under Frame beneath the held pixels, row-major.
   *  @param known The frame as flush_split() left it, row-major. */
  template <int W, int H>
  static void release(Filter::Pixel::Feedback<W, H> &feedback,
                      const Pixel *under, const Pixel *known) {
    using Feedback = Filter::Pixel::Feedback<W, H>;
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x) {
        const int slot = held_slot(feedback, y, x);
        if (slot < 0)
          continue;
        const uint16_t t = feedback.split_hold.held->coverage.cover[slot] &
                           Feedback::TRANSMITTANCE_BITS;
        auto swap = [t](uint16_t covered, uint16_t was, uint16_t now) {
          const int32_t v = int32_t(covered) - int32_t(lerp_q16(0, was, t)) +
                            int32_t(lerp_q16(0, now, t));
          return static_cast<uint16_t>(std::min(std::max(v, 0), 65535));
        };
        Pixel &dst = feedback.split_hold.held->frames.current[y * W + x];
        const Pixel &k = known[y * W + x], &u = under[y * W + x];
        dst = Pixel(swap(dst.r, k.r, u.r), swap(dst.g, k.g, u.g),
                    swap(dst.b, k.b, u.b));
      }
    feedback.split_hold.release();
  }
};

} // namespace hs_test
