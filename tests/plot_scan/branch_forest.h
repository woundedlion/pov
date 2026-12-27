/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Plot::BranchForest and Scan::BranchForest tests.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

#include "core/animation/branch_growth.h"
#include "core/render/plot/branch_forest.h"
#include "core/render/scan/branch_forest.h"
#include "effects/ForkFest.h"
#include "tests/branch_configs.h"
#include "tests/plot_scan/fixture.h"

namespace hs_test {
namespace plot_scan_tests {

namespace branch_forest_detail {

/// Small forest capacity for raster tests.
template <int W>
using TestForest = Animation::BranchGrowth<W, 65536, 128, 128, 256>;

/** @brief Applies the chain's lifetime gate and optional fade.
 * @tparam ForestT Branch simulation type.
 * @param age Node age in frames.
 * @param life Node lifetime in frames.
 * @param curve Stored fade curve.
 * @param faded Whether to evaluate the fade inside the lifetime gate.
 * @return Opacity for the node age. */
template <typename ForestT>
float chain_alpha(float age, float life, Animation::BranchFadeCurve curve,
                  bool faded = true) {
  if (age < 0.0f || age >= life)
    return 0.0f;
  return faded ? ForestT::fade_alpha(curve, age / life) : 1.0f;
}

/** @brief Builds deterministic branching parameters for the test forest.
 * @param mode Growth mode.
 * @param layout Root distribution.
 * @return Branching parameters with a fixed seed. */
inline Animation::BranchingParams make_test_params(
    Animation::BranchGrowthMode mode = Animation::BranchGrowthMode::CONTINUOUS,
    Animation::BranchRootLayout layout = Animation::BranchRootLayout::SINGLE) {
  Animation::BranchingParams p{};
  p.growth_mode = mode;
  p.root_layout = layout;
  p.seeds = 1u;
  p.max_depth = 3u;
  p.branches = 2u;
  p.branch_angle_rad = 0.7f;
  p.span_arc = 0.45f;
  p.fork_scale = 0.75f;
  p.speed_scale = 0.9f;
  p.midpoint_mode = Animation::BranchMidpointMode::LIGHTNING;
  p.subdivisions = 4u;
  p.fork_depth = 2u;
  p.jaggedness = 0.2f;
  p.roughness = 0.85f;
  p.midpoint_fork = 0.45f;
  p.growth_speed = 1.6f;
  p.spawn_rate = 2.0f;
  p.max_active_tips = 64u;
  p.fade_curve = Animation::BranchFadeCurve::CRISP;
  p.fade_seconds = 6.0f;
  p.fork_ttl = 0.8f;
  p.noise_type = Animation::BranchNoiseType::SIMPLEX;
  p.steering_mode = Animation::BranchSteeringMode::DEFLECT;
  p.animate_noise = false;
  p.seed = 42u;
  p.stroke = Animation::BranchStroke::PLOT;
  return p;
}

/** @brief Makes a forest in the persistent arena, seeds it and advances it one
 *         frame at a time.
 * @tparam ForestT Branch simulation type.
 * @param params Branching parameters.
 * @param frames Frames to advance.
 * @return Forest that lives until the caller's persistent arena scope ends. */
template <typename ForestT>
inline ForestT *grown_forest(const Animation::BranchingParams &params,
                             int frames) {
  auto *forest = persistent_arena.make<ForestT>();
  forest->init(persistent_arena, 16.0f);
  forest->regrow(params);
  for (int i = 0; i < frames; ++i)
    forest->advance(1.0f);
  return forest;
}

/** @brief Builds parameters for a tree that forks at its midpoints without
 *         noise.
 * @return Branching parameters with a fixed seed. */
inline Animation::BranchingParams midpoint_fork_params() {
  auto p = make_test_params();
  p.subdivisions = 2u;
  p.fork_depth = 1u;
  p.jaggedness = 0.25f;
  p.midpoint_fork = 1.0f;
  p.max_depth = 2u;
  p.fade_seconds = 1.0f;
  p.growth_speed = 1.2f;
  p.noise_type = Animation::BranchNoiseType::NONE;
  return p;
}

/** @brief Builds parameters for a tree of short straight spans that fork at
 *         every midpoint.
 * @param fork_ttl Lifetime scale of a forked branch.
 * @return Branching parameters with a fixed seed. */
inline Animation::BranchingParams short_span_fork_params(float fork_ttl) {
  auto p = midpoint_fork_params();
  p.subdivisions = 1u;
  p.span_arc = 0.09f;
  p.jaggedness = 0.0f;
  p.interval_jitter = 0.0f;
  p.fork_ttl = fork_ttl;
  p.fork_scale = 1.05f;
  p.speed_scale = 0.82f;
  return p;
}

/** @brief Nearest pixel, as wrapped column and clamped row.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @param pc Subpixel position.
 * @return Column and row. */
template <int W, int H>
inline std::pair<int, int> nearest_pixel(const math::PixelCoords &pc) {
  return {math::fast_wrap(static_cast<int>(std::lroundf(pc.x)), W),
          std::clamp(static_cast<int>(std::lroundf(pc.y)), 0, H - 1)};
}

/** @brief Whether a block slot is among a parent run's joined entries.
 * @param run Decoded parent Scan run.
 * @param slot Child block's handle slot.
 * @return True when a joined entry names the slot. */
template <typename Run>
inline bool joined_to_parent(const Run &run, uint16_t slot) {
  return std::any_of(run.joined, run.joined + run.group.joined_cap,
                     [&](const auto &join) {
                       return join.is_block_slot() && join.index() == slot;
                     });
}

/// Records plotted samples by wrapped column and clamped row.
template <int W, int H> struct HitRecorder {
  /// Input points are already in world coordinates.
  static constexpr bool world_transform_is_identity = true;
  /// Number of hits per pixel in row-major order.
  std::vector<int> counts = std::vector<int>(size_t(W) * H, 0);
  /// Number of hits across the entire frame.
  int total_plots = 0;
  /** @brief Records one hit in the nearest pixel.
   * @param x Sample column before wrapping.
   * @param y Sample row before clamping. */
  void record(float x, float y) {
    const auto [ix, iy] = nearest_pixel<W, H>({x, y});
    ++counts[size_t(iy) * W + ix];
    ++total_plots;
  }
  /** @brief Records a projected world-space hit.
   * @param v World-space sample. */
  void plot(Canvas &, const math::Vector &v, const Pixel &, float, float) {
    const math::PixelCoords pc = math::vector_to_pixel<W, H>(v);
    record(pc.x, pc.y);
  }
  /** @brief Records a subpixel hit.
   * @param x Sample column.
   * @param y Sample row. */
  void plot(Canvas &, float x, float y, const Pixel &, float, float) {
    record(x, y);
  }
  /** @brief Records an integer pixel hit.
   * @param x Sample column.
   * @param y Sample row. */
  void plot(Canvas &, int x, int y, const Pixel &, float, float) {
    record(static_cast<float>(x), static_cast<float>(y));
  }
};

/// Records each plotted pixel's red channel, or -1 where nothing plotted.
template <int W, int H> struct RedRecorder {
  /// Input points are already in world coordinates.
  static constexpr bool world_transform_is_identity = true;
  /// Red channel per pixel in row-major order.
  std::vector<int> red = std::vector<int>(size_t(W) * H, -1);
  /** @brief Records an integer pixel hit.
   * @param x Sample column.
   * @param y Sample row.
   * @param color Shaded color. */
  void plot(Canvas &, int x, int y, const Pixel &color, float, float) {
    red[size_t(y) * W + math::fast_wrap(x, W)] = color.r;
  }
};

/** @brief Renders a frame-time forest reference.
 * @tparam W,H Canvas dimensions.
 * @tparam PIECE_MAX Vertex capacity per piece.
 * @tparam ForestT Branch simulation type.
 * @param forest Forest to draw.
 * @param eval_q8 Sample time in Q8 frames, or empty to use the current time.
 * @param alpha_scale Multiplier on visible alpha.
 * @param clip Optional clip region.
 * @return Pixels in row-major order. */
template <int W, int H, size_t PIECE_MAX = 64, typename ForestT>
inline std::vector<Pixel> render_frame_time_pixels(
    const ForestT &forest, std::optional<uint32_t> eval_q8 = std::nullopt,
    float alpha_scale = 1.0f, const ClipRegion *clip = nullptr) {
  using AA = Filter::Screen::AntiAlias<W, H>;
  StubEffect effect(W, H);
  if (clip)
    effect.set_clip(clip->y_start, clip->y_end, clip->x_start, clip->x_end);
  Canvas canvas(effect);
  Pipeline<W, H, AA> pipeline{AA()};
  Plot::BranchChainMeta bound{};
  auto bind = [&](const Plot::BranchChainMeta &m) { bound = m; };
  auto shader = [&](const math::Vector &, Fragment &f) {
    const float age = f.v1 + bound.frame_span_frames;
    const float a =
        chain_alpha<ForestT>(age, bound.life_frames, bound.fade_curve) *
        alpha_scale;
    f.color = Color4(Pixel(60000, 32000, 12000), a);
  };
  Plot::BranchForest::draw_frame_time<W, H, PIECE_MAX, false>(
      forest, pipeline, canvas, bind, shader, eval_q8);
  return canvas_pixels<W, H>(canvas);
}

/** @brief Draws a uniformly colored Scan forest without an orientation.
 * @tparam W,H Canvas dimensions.
 * @param forest Forest to draw.
 * @param sink Destination pipeline.
 * @param canvas Destination canvas.
 * @param style Branch stroke controls.
 * @param color Uniform base color.
 * @return Draw statistics. */
template <int W, int H, typename ForestT, typename PipelineT>
inline Scan::BranchScanDrawStats
draw_scan_color(const ForestT &forest, PipelineT &sink, Canvas &canvas,
                const Scan::BranchScanStyle &style, const Pixel &color) {
  Scan::BranchScanDrawStats stats{};
  const auto shade = [&](Animation::BranchFadeCurve, float, float, float, float,
                         uint8_t, float) { return Color4(color, 1.0f); };
  Scan::BranchForest::draw<W, H>(
      forest, sink, canvas, style, shade,
      static_cast<const math::Orientation<1> *>(nullptr), &stats);
  return stats;
}

/** @brief Checks that every one-row clip band draws the full frame's row.
 * @tparam W,H Canvas dimensions.
 * @param forest Forest to draw.
 * @param style Branch stroke controls.
 * @return Hits per pixel of the unclipped draw, in row-major order. */
template <int W, int H, typename ForestT>
inline std::vector<int>
expect_scan_row_band_parity(const ForestT &forest,
                            const Scan::BranchScanStyle &style) {
  const auto draw = [&](int lo, int hi) {
    StubEffect effect(W, H);
    effect.set_margin(0);
    effect.set_clip(lo, hi, 0, W);
    Canvas canvas(effect);
    HitRecorder<W, H> hits;
    draw_scan_color<W, H>(forest, hits, canvas, style,
                          Pixel(60000, 40000, 20000));
    return hits.counts;
  };
  const auto full = draw(0, H);
  for (int y = 0; y < H; ++y) {
    HS_CONTEXT("row", y);
    const auto band = draw(y, y + 1);
    HS_EXPECT_TRUE(std::equal(full.begin() + y * W, full.begin() + (y + 1) * W,
                              band.begin() + y * W));
  }
  return full;
}

/** @brief Checks that a run's first node plots exactly once at its birth.
 * @tparam W,H Canvas dimensions.
 * @param forest Forest to draw.
 * @param block Block holding the run.
 * @param run Run index within the block. */
template <int W, int H, typename ForestT>
inline void expect_single_hit(const ForestT &forest,
                              const Animation::BranchBlockHeader &block,
                              uint8_t run) {
  HS_CONTEXT("run", run);
  uint32_t birth = 0u;
  const auto pivot = forest.read_plot_node(block, run, 0u, birth).pos();
  StubEffect effect(W, H);
  Canvas canvas(effect);
  HitRecorder<W, H> rec;
  int hits = 0;
  auto shade = [&](const math::Vector &pos, Fragment &f) {
    if (math::dot(pos - pivot, pos - pivot) < 1e-10f)
      ++hits;
    f.color = Color4(Pixel(65535, 65535, 65535), 0.5f);
  };
  Plot::BranchForest::draw_frame_time<W, H, 64, false>(
      forest, rec, canvas, [](const Plot::BranchChainMeta &) {}, shade, birth);
  HS_EXPECT_EQ(hits, 1);
}

/** @brief Parameters for an unbranched column-time stroke.
 * @param mode Growth mode.
 * @param layout Root distribution.
 * @return Deterministic branch settings. */
inline Animation::BranchingParams
column_time_params(Animation::BranchGrowthMode mode,
                   Animation::BranchRootLayout layout) {
  auto p = make_test_params(mode, layout);
  p.seeds = 1u;
  p.subdivisions = 0u;
  p.branches = 1u;
  p.max_depth = 1u;
  p.growth_speed = 2.0f;
  p.fade_curve = Animation::BranchFadeCurve::CRISP;
  p.fade_seconds = 10.0f;
  p.noise_type = Animation::BranchNoiseType::NONE;
  return p;
}

/** @brief Compares timed coverage with a frozen draw at each column's time.
 * @tparam W,H Canvas dimensions.
 * @tparam WorldAt World transform factory.
 * @param forest Forest to draw.
 * @param frame Timed pixels in row-major order.
 * @param color Reference stroke color.
 * @param faded Whether to apply the fade curve.
 * @param max_mismatched_cols Allowed column disagreements.
 * @param world_at World transform for each sample time. */
template <int W, int H, typename WorldAt>
inline void expect_frozen_columns(const TestForest<W> &forest,
                                  const std::vector<Pixel> &frame, Pixel color,
                                  bool faded, int max_mismatched_cols,
                                  WorldAt world_at) {
  using AA = Filter::Screen::AntiAlias<W, H>;
  int mismatched_cols = 0;
  int reference_lit = 0;
  for (int col = 0; col < W; ++col) {
    const float col_t = Spacetime::SamplingSurface<W>::time(col);
    StubEffect ref_fx(W, H);
    ref_fx.set_clip(0, H, col, col + 1);
    Canvas ref_cv(ref_fx);
    Pipeline<W, H, AA> ref_pipe{AA()};
    const uint32_t eval_q8 =
        forest.frame_start_q8() +
        static_cast<uint32_t>(
            std::lroundf(col_t * static_cast<float>(forest.frame_end_q8() -
                                                    forest.frame_start_q8())));
    const auto world = world_at(col_t);
    Plot::BranchChainMeta bmeta{};
    auto bind = [&](const Plot::BranchChainMeta &m) { bmeta = m; };
    auto fsh = [&](const math::Vector &, Fragment &f) {
      const float age = f.v1 + bmeta.frame_span_frames;
      const float a = chain_alpha<TestForest<W>>(age, bmeta.life_frames,
                                                 bmeta.fade_curve, faded);
      f.color = Color4(color, a);
    };
    Plot::BranchForest::draw_frame_time<W, H, 32, false>(
        forest, ref_pipe, ref_cv, bind, fsh, eval_q8, world);
    const auto timed_lit = [&](int y) {
      return !is_black(frame[size_t(y) * W + col]);
    };
    const auto ref_lit = [&](int y) { return !is_black(ref_cv(col, y)); };
    bool mismatch = false;
    for (int y = 0; y < H; ++y) {
      reference_lit += ref_lit(y);
      bool timed_near = false, ref_near = false;
      for (int row = std::max(0, y - 1); row < std::min(H, y + 2); ++row) {
        timed_near |= timed_lit(row);
        ref_near |= ref_lit(row);
      }
      mismatch |= (timed_lit(y) && !ref_near) || (ref_lit(y) && !timed_near);
    }
    mismatched_cols += mismatch;
  }
  HS_EXPECT_GT(reference_lit, 0);
  // Allow isolated differences at the two arm seams and the growth front.
  HS_EXPECT_LE(mismatched_cols, max_mismatched_cols);
}

/** @brief Grows one isolated equatorial Scan group.
 * @tparam W Canvas width.
 * @return Forest owned by the persistent arena. */
template <int W> inline TestForest<W> *isolated_scan_group() {
  auto p = make_test_params(Animation::BranchGrowthMode::BURST,
                            Animation::BranchRootLayout::EQUATOR);
  p.stroke = Animation::BranchStroke::SCAN;
  p.seeds = 1u;
  p.max_depth = 1u;
  p.branches = 1u;
  p.max_active_tips = 1u;
  p.subdivisions = 2u;
  p.fork_depth = 0u;
  p.span_arc = 0.28f;
  p.fade_seconds = 10.0f;
  p.spawn_rate = 0.0f;
  return grown_forest<TestForest<W>>(p, 16);
}

/** @brief Records a clipped draw of one Scan group.
 * @tparam W,H Canvas dimensions.
 * @param forest Forest to draw.
 * @param rows Number of rows starting at the north pole.
 * @param hits Per-pixel hit counts.
 * @param time Optional canvas column basis.
 * @return Draw statistics. */
template <int W, int H>
inline Scan::BranchScanDrawStats
record_isolated_group(const TestForest<W> &forest, int rows,
                      HitRecorder<W, H> &hits,
                      const Scan::ColumnBasis *time = nullptr) {
  StubEffect effect(W, H);
  effect.set_clip(0, rows, 0, W);
  Canvas canvas(effect);
  std::optional<Scan::ColumnBasisScope> installed;
  if (time)
    installed.emplace(canvas, *time);
  return draw_scan_color<W, H>(forest, hits, canvas, {2.4f, 0.78f, 1.0f},
                               Pixel(60000, 40000, 20000));
}

} // namespace branch_forest_detail

/** @brief Frame-time clip-banded draws equal the unclipped draw inside each band. */
inline void test_branch_forest_frame_time_clip_band_parity() {
  constexpr int W = 96, H = 48;
  const ScopedTemporalSampling sampling(false);

  ScratchScope persist_scope(persistent_arena);
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          branch_forest_detail::make_test_params(), 18);

  const auto full =
      branch_forest_detail::render_frame_time_pixels<W, H>(*forest);
  HS_EXPECT_GT(count_lit(full), size_t{20});

  for (int y0 : {0, H / 2}) {
    for (int x0 : {0, W / 2}) {
      ClipRegion clip{y0, y0 + H / 2, x0, x0 + W / 2, 1, W, H};
      const auto banded = branch_forest_detail::render_frame_time_pixels<W, H>(
          *forest, std::nullopt, 1.0f, &clip);
      for (int y = 0; y < H; ++y) {
        for (int x = 0; x < W; ++x) {
          const bool in_band =
              y >= y0 && y < y0 + H / 2 && x >= x0 && x < x0 + W / 2;
          const bool in_margin =
              y >= y0 - 1 && y < y0 + H / 2 + 1 &&
              ((x >= x0 - 1 && x < x0 + W / 2 + 1) || (x0 == 0 && x == W - 1) ||
               (x0 + W / 2 == W && x == 0));
          const Pixel &got = banded[size_t(y) * W + x];
          if (in_band)
            HS_EXPECT_EQ(got, full[size_t(y) * W + x]);
          else if (!in_margin)
            HS_EXPECT_TRUE(is_black(got));
        }
      }
    }
  }
}

/** @brief Splitting a chain into small pieces matches single-piece output bit-for-bit. */
inline void test_branch_forest_frame_time_piece_split_parity() {
  constexpr int W = 96, H = 48;
  const ScopedTemporalSampling sampling(false);
  ScratchScope persist_scope(persistent_arena);
  auto p = branch_forest_detail::make_test_params();
  p.subdivisions = 5u;
  p.jaggedness = 0.05f;
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          p, 20);

  const auto whole =
      branch_forest_detail::render_frame_time_pixels<W, H, 64>(*forest);
  const auto split =
      branch_forest_detail::render_frame_time_pixels<W, H, 4>(*forest);
  HS_EXPECT_GT(count_lit(whole), size_t{20});
  HS_EXPECT_EQ(whole, split);
}

/** @brief Splitting a tree into small pieces preserves its plot count. */
inline void test_branch_forest_piece_split_preserves_plot_count() {
  constexpr int W = 144, H = 72;
  const ScopedTemporalSampling sampling(false);
  ScratchScope persist_scope(persistent_arena);
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          branch_forest_detail::midpoint_fork_params(), 6);

  using HitRec = branch_forest_detail::HitRecorder<W, H>;

  auto record_tree = [&](bool split_pieces, HitRec &rec) {
    StubEffect effect(W, H);
    Canvas canvas(effect);
    Plot::BranchChainMeta bound{};
    auto bind = [&](const Plot::BranchChainMeta &m) { bound = m; };
    auto shader = [&](const math::Vector &, Fragment &f) {
      const float age = f.v1 + bound.frame_span_frames;
      const float a = branch_forest_detail::chain_alpha<
          branch_forest_detail::TestForest<W>>(age, bound.life_frames,
                                               bound.fade_curve, false);
      f.color = Color4(Pixel(65535, 65535, 65535), a);
    };
    if (split_pieces)
      Plot::BranchForest::draw_frame_time<W, H, 3, false>(*forest, rec, canvas,
                                                          bind, shader);
    else
      Plot::BranchForest::draw_frame_time<W, H, 64, false>(*forest, rec, canvas,
                                                           bind, shader);
  };

  HitRec whole_rec{};
  HitRec split_rec{};
  record_tree(false, whole_rec);
  record_tree(true, split_rec);
  HS_EXPECT_GT(whole_rec.total_plots, 4);
  HS_EXPECT_EQ(whole_rec.total_plots, split_rec.total_plots);
}

/** @brief A fork that owns its first node plots the shared pivot once. */
inline void test_branch_forest_owned_fork_pivot_plots_once() {
  constexpr int W = 144, H = 72;
  const ScopedTemporalSampling sampling(false);
  ScratchScope persist_scope(persistent_arena);
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          branch_forest_detail::short_span_fork_params(1.0f), 0);
  const auto *block = forest->first_block();
  HS_EXPECT_TRUE(block != nullptr);
  bool owned_fork = false;
  if (block) {
    for (uint8_t r = 1u; r < block->run_count; ++r) {
      const auto &fork = forest->run_header(*block, r);
      if (fork.is_continuation() || !fork.owns_first() || fork.is_dead() ||
          fork.parent_run < block->retired_count ||
          fork.parent_run >= block->run_count)
        continue;
      const auto &parent = forest->run_header(*block, fork.parent_run);
      if (parent.is_dead() || fork.parent_node >= parent.node_count)
        continue;
      owned_fork = true;
      branch_forest_detail::expect_single_hit<W, H>(*forest, *block, r);
    }
  }
  HS_EXPECT_TRUE(owned_fork);
}

/** @brief A child block's root plots once when it is not the block's first run. */
inline void test_branch_forest_reordered_child_root_plots_once() {
  constexpr int W = 144, H = 72;
  const ScopedTemporalSampling sampling(false);
  ScratchScope persist_scope(persistent_arena);
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          branch_forest_detail::short_span_fork_params(0.4f), 0);
  forest->advance(2.0f);
  bool reordered_root = false;
  for (const auto *child = forest->first_block(); child;
       child = forest->next_block(child)) {
    const Animation::BranchBlockHeader *parent = nullptr;
    if (!forest->resolve_block_parent(*child, parent))
      continue;
    for (uint8_t r = 1u; r < child->run_count; ++r) {
      if (forest->run_header(*child, r).parent_run != 0xFFu)
        continue;
      reordered_root = true;
      branch_forest_detail::expect_single_hit<W, H>(*forest, *child, r);
    }
  }
  HS_EXPECT_TRUE(reordered_root);
}

/** @brief A single-node chain at its birth tick plots one lit dot. */
inline void test_branch_forest_isolated_node_plots_once() {
  constexpr int W = 144, H = 72;
  const ScopedTemporalSampling sampling(false);
  ScratchScope persist_scope(persistent_arena);
  auto single_p = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::BURST, Animation::BranchRootLayout::EQUATOR);
  single_p.seeds = 1u;
  single_p.subdivisions = 0u;
  single_p.branches = 1u;
  single_p.max_depth = 1u;
  single_p.growth_speed = 0.05f;
  single_p.spawn_rate = 0.2f;
  single_p.noise_type = Animation::BranchNoiseType::NONE;
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          single_p, 0);
  const auto *b0 = forest->first_block();
  HS_EXPECT_TRUE(b0 != nullptr);
  if (b0) {
    std::array<uint32_t, Animation::BRANCH_PLOT_RUN_NODES> births{};
    forest->decode_run_births(*b0, 0u, births.data());
    HS_EXPECT_TRUE(forest->run_header(*b0, 0u).node_count == 1u ||
                   births[1] > births[0]);
    const auto pn0 = forest->read_plot_node(*b0, 0u, 0u);
    const math::PixelCoords pc0 = math::vector_to_pixel<W, H>(pn0.pos());
    const auto [rx, ry] = branch_forest_detail::nearest_pixel<W, H>(pc0);

    branch_forest_detail::HitRecorder<W, H> one_rec{};
    {
      StubEffect effect(W, H);
      Canvas canvas(effect);
      auto shader = [](const math::Vector &, Fragment &f) {
        f.color = Color4(Pixel(65535, 65535, 65535), 0.5f);
      };
      Plot::BranchForest::draw_frame_time<W, H, 64, false>(
          *forest, one_rec, canvas, [](const Plot::BranchChainMeta &) {},
          shader, births[0]);
    }
    HS_EXPECT_EQ(one_rec.total_plots, 1);
    HS_EXPECT_EQ(one_rec.counts[size_t(ry) * W + rx], 1);

    const auto single_node_pixels =
        branch_forest_detail::render_frame_time_pixels<W, H>(*forest, births[0],
                                                             0.5f);
    size_t single_lit = 0;
    for (const Pixel &px : single_node_pixels) {
      if (!is_black(px)) {
        ++single_lit;
        HS_EXPECT_LE(px.r, uint16_t{34000});
      }
    }
    HS_EXPECT_GT(single_lit, size_t{0});
  }
}

/** @brief Growing branch visible length increases monotonically across eval times. */
inline void test_branch_forest_growing_length_increases_with_time() {
  constexpr int W = 144, H = 72;
  const ScopedTemporalSampling sampling(false);
  ScratchScope persist_scope(persistent_arena);
  auto p = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::CONTINUOUS,
      Animation::BranchRootLayout::SINGLE);
  p.seeds = 1u;
  p.subdivisions = 0u;
  p.branches = 1u;
  p.max_depth = 1u;
  p.growth_speed = 1.5f;
  p.noise_type = Animation::BranchNoiseType::NONE;
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          p, 6);

  const uint32_t t_start = forest->frame_start_q8();
  const uint32_t t_end = forest->frame_end_q8();
  const uint32_t t_mid = t_start + (t_end - t_start) / 2u;

  auto lit_count = [&](uint32_t eq8) {
    const auto pix =
        branch_forest_detail::render_frame_time_pixels<W, H>(*forest, eq8);
    return count_lit(pix);
  };
  const size_t c0 = lit_count(t_start);
  const size_t c1 = lit_count(t_mid);
  const size_t c2 = lit_count(t_end);
  HS_EXPECT_LE(c0, c1);
  HS_EXPECT_LE(c1, c2);
  HS_EXPECT_GT(c2, c0);
}

/** @brief Zero-spin branch strokes preserve the frame-time age gradient and energy. */
inline void test_branch_forest_column_time_zero_spin_matches_frame_time() {
  constexpr int W = 96, H = 48;
  ScratchScope persist_scope(persistent_arena);
  auto p = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::BURST, Animation::BranchRootLayout::EQUATOR);
  p.seeds = 2u;
  p.subdivisions = 0u;
  p.branches = 1u;
  p.max_depth = 1u;
  p.spawn_rate = 0.2f;
  p.growth_speed = 0.8f;
  p.fade_seconds = 16.0f;
  p.noise_type = Animation::BranchNoiseType::NONE;
  constexpr int FRAMES = 12;
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          p, FRAMES);
  HS_EXPECT_EQ(forest->stats().growing_chains, uint32_t{0});

  using AA = Filter::Screen::AntiAlias<W, H>;
  const auto shade = [](float age_start) {
    return Color4(Pixel(60000, 32000, 12000), age_start / FRAMES);
  };
  std::vector<Pixel> ft;
  {
    const ScopedTemporalSampling sampling(false);
    StubEffect effect(W, H);
    Canvas canvas(effect);
    Pipeline<W, H, AA> pipeline{AA()};
    Plot::BranchForest::draw_frame_time<W, H, 64, false>(
        *forest, pipeline, canvas, [](const Plot::BranchChainMeta &) {},
        [&](const math::Vector &, Fragment &f) { f.color = shade(f.v1); });
    ft = canvas_pixels<W, H>(canvas);
  }

  std::vector<Pixel> ct;
  {
    const ScopedTemporalSampling sampling(true);
    StubEffect effect(W, H);
    Canvas canvas(effect);
    Pipeline<W, H, AA> pipeline{AA()};
    Plot::BranchForest::draw_column_time<W, H, 128, 32, 4, false>(
        *forest, pipeline, pipeline, canvas,
        [&](const Plot::BranchChainAttr &, float age_start, float, float) {
          return shade(age_start);
        });
    ct = canvas_pixels<W, H>(canvas);
  }

  HS_EXPECT_GT(expect_frames_within("branch age", ct, ft, 512), 20);
  HS_EXPECT_NEAR_REL(frame_energy(ct), frame_energy(ft), 0.02);
}

/** @brief Column-time continuation runs preserve one splat per junction. */
inline void test_branch_forest_column_time_continuation_matches_single_run() {
  constexpr int W = 96, H = 48;
  const ScopedTemporalSampling sampling(true);
  ScratchScope persist_scope(persistent_arena);
  auto p = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::BURST, Animation::BranchRootLayout::SINGLE);
  p.stroke = Animation::BranchStroke::SCAN;
  p.fork_depth = 0u;
  p.max_depth = 1u;
  p.growth_speed = 2.0f;

  using AA = Filter::Screen::AntiAlias<W, H>;
  Pipeline<W, H, AA> rigid{AA()};
  const math::MobiusGenerator flow{{0.3f, 0.2f}, {0.1f, -0.1f}, {-0.1f, 0.2f}};
  const auto params = math::mobius_exp(flow, 0.1f);
  Render::MobiusPlacement placement(params);
  placement.advance();
  Pipeline<W, H, Filter::World::Mobius, AA> forward{
      Filter::World::Mobius(placement), AA()};

  auto render = [&](uint8_t run_limit, auto &pipeline, bool split) {
    ScratchScope forest_scope(persistent_arena);
    auto *forest = persistent_arena.make<branch_forest_detail::TestForest<W>>();
    forest->init(persistent_arena, 16.0f);
    forest->set_scan_limits(run_limit, 0u);
    forest->regrow(p);
    for (int i = 0; i < 32; ++i)
      forest->advance(1.0f);
    HS_EXPECT_EQ(forest->stats().growing_chains, 0u);
    HS_EXPECT_EQ(forest->stats().live_runs > 1u, split);
    StubEffect effect(W, H);
    Canvas canvas(effect);
    auto shade = [](const Plot::BranchChainAttr &, float, float, float) {
      return Color4(Pixel(32000, 12000, 12000), 0.5f);
    };
    Plot::BranchForest::draw_column_time<W, H, 128, 2, 4, true>(
        *forest, pipeline, rigid, canvas, shade);
    return canvas_pixels<W, H>(canvas);
  };
  const auto matches = [&](auto &pipeline) {
    const auto single = render(64u, pipeline, false);
    const auto split = render(4u, pipeline, true);
    HS_EXPECT_GT(frame_energy(single), uint64_t{0});
    HS_EXPECT_TRUE(single == split);
  };
  matches(rigid);
  matches(forward);
}

/** @brief Spinning growth matches frozen column orientations. */
inline void test_branch_forest_column_time_spin_growth() {
  constexpr int W = 144, H = 72;
  const ScopedTemporalSampling sampling(true);
  ScratchScope persist_scope(persistent_arena);
  const auto p = branch_forest_detail::column_time_params(
      Animation::BranchGrowthMode::CONTINUOUS,
      Animation::BranchRootLayout::SINGLE);
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          p, 5);

  using AA = Filter::Screen::AntiAlias<W, H>;
  math::Orientation<> orient(math::Quaternion{});
  orient.push(math::make_rotation(math::Y_AXIS, 0.25f));
  using TimedPipe = Pipeline<W, H, Filter::World::Orient, AA>;
  TimedPipe timed{Filter::World::Orient(orient), AA()};
  timed.init_storage(persistent_arena);
  Pipeline<W, H, AA> sink{AA()};

  auto col_shade = [&](const Plot::BranchChainAttr &attr, float age_start,
                       float, float time) {
    const float a =
        branch_forest_detail::chain_alpha<branch_forest_detail::TestForest<W>>(
            age_start + time, attr.life_frames, attr.fade_curve());
    return Color4(Pixel(60000, 45000, 20000), a);
  };
  std::vector<Pixel> frame1;
  {
    StubEffect effect(W, H);
    Canvas canvas(effect);
    Plot::BranchForest::draw_column_time<W, H, 128, 32, 4, false>(
        *forest, timed, sink, canvas, col_shade);
    frame1 = canvas_pixels<W, H>(canvas);
  }
  const uint64_t energy = frame_energy(frame1);
  HS_EXPECT_GT(energy, uint64_t{0});

  branch_forest_detail::expect_frozen_columns<W, H>(
      *forest, frame1, Pixel(60000, 45000, 20000), true, 4, [&](float col_t) {
        const math::RotationMatrix rotation(orient.sample(col_t));
        return [rotation](const math::Vector &v) { return rotation.apply(v); };
      });

  forest->advance(1.0f);
  orient.push(math::make_rotation(math::Y_AXIS, 0.50f));
  StubEffect effect2(W, H);
  Canvas canvas2(effect2);
  Plot::BranchForest::draw_column_time<W, H, 128, 32, 4, false>(
      *forest, timed, sink, canvas2, col_shade);
  const std::vector<Pixel> frame2 = canvas_pixels<W, H>(canvas2);
  const uint64_t energy2 = frame_energy(frame2);
  HS_EXPECT_GT(energy2, energy);
}

/** @brief Mobius strokes match frozen column transforms. */
inline void test_branch_forest_column_time_mobius() {
  constexpr int W = 144, H = 72;
  const ScopedTemporalSampling sampling(true);
  ScratchScope persist_scope(persistent_arena);
  // Equatorial roots keep the Mobius chord oracle away from the poles.
  const auto p = branch_forest_detail::column_time_params(
      Animation::BranchGrowthMode::BURST, Animation::BranchRootLayout::EQUATOR);
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          p, 12);
  using AA = Filter::Screen::AntiAlias<W, H>;
  HS_EXPECT_EQ(forest->stats().growing_chains, 0u);

  const math::MobiusGenerator flow{{0.28f, 2.0f}, {}, {}};
  math::MobiusParams mp = math::mobius_exp(flow, 0.1f);
  Render::MobiusPlacement placement(mp);
  placement.advance();
  mp = math::mobius_exp(flow, 0.35f);
  placement.advance();

  using MobiusPipe = Pipeline<W, H, Filter::World::Mobius, AA>;
  MobiusPipe mobius_pipe{Filter::World::Mobius(placement), AA()};
  Pipeline<W, H, AA> sink{AA()};

  auto col_shade = [&](const Plot::BranchChainAttr &attr, float age_start,
                       float, float time) {
    const float a =
        branch_forest_detail::chain_alpha<branch_forest_detail::TestForest<W>>(
            age_start + time, attr.life_frames, attr.fade_curve(), false);
    return Color4(Pixel(65535, 30000, 45000), a);
  };
  std::vector<Pixel> mframe;
  {
    StubEffect effect(W, H);
    Canvas canvas(effect);
    Plot::BranchForest::draw_column_time<W, H, 128, 32, 4, false>(
        *forest, mobius_pipe, sink, canvas, col_shade);
    mframe = canvas_pixels<W, H>(canvas);
  }
  HS_EXPECT_GT(frame_energy(mframe), uint64_t{0});
  // The frozen oracle joins mapped nodes with great-circle chords.
  branch_forest_detail::expect_frozen_columns<W, H>(
      *forest, mframe, Pixel(65535, 30000, 45000), false, 8, [&](float col_t) {
        const auto map = placement.at(col_t);
        return [map](const math::Vector &v) { return map.to_display(v); };
      });
}

/** @brief Column-time strokes record every drawn node into world history at its
 *         source position, short edges included. */
inline void test_branch_forest_column_time_records_world_history() {
  constexpr int W = 144, H = 72;
  constexpr float TOLERANCE = 1e-3f;
  const ScopedTemporalSampling sampling(true);
  ScratchScope persist_scope(persistent_arena);
  auto p = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::BURST, Animation::BranchRootLayout::SINGLE);
  p.subdivisions = 0u;
  p.fork_depth = 0u;
  p.branches = 1u;
  p.max_depth = 1u;
  p.growth_speed = 0.8f;
  p.fade_seconds = 16.0f;
  p.noise_type = Animation::BranchNoiseType::NONE;
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          p, 6);

  std::vector<math::Vector> nodes;
  size_t born = 0;
  const auto *block = forest->first_block();
  HS_EXPECT_TRUE(block && forest->next_block(block) == nullptr);
  if (!block)
    return;
  for (uint8_t r = 0; r < block->run_count; ++r) {
    const auto &run = forest->run_header(*block, r);
    if (run.is_dead())
      continue;
    for (uint8_t n = 0; n < run.node_count; ++n) {
      uint32_t birth = 0u;
      nodes.push_back(forest->read_plot_node(*block, r, n, birth).pos());
      if (birth <= forest->frame_start_q8())
        born = nodes.size();
    }
  }
  HS_EXPECT_GT(born, size_t{4});
  const auto edge_distance = [](const math::Vector &v, const math::Vector &a,
                                const math::Vector &b) {
    const math::Vector ab = b - a;
    const float span = math::dot(ab, ab);
    const float s =
        span > 0.0f ? hs::clamp(math::dot(v - a, ab) / span, 0.0f, 1.0f) : 0.0f;
    return (v - (a + ab * s).normalized()).length();
  };

  using AA = Filter::Screen::AntiAlias<W, H>;
  using Trails = Filter::World::Trails<4096>;
  Pipeline<W, H, AA> sink{AA()};
  const auto expect_recorded = [&]<int STEADY_POINTS>(
                                   auto &timed,
                                   const Spacetime::PoseTable *poses,
                                   float sweep) {
    timed.init_storage(persistent_arena);
    StubEffect effect(W, H);
    Canvas canvas(effect);
    Plot::BranchForest::draw_column_time<W, H, 128, 32, STEADY_POINTS, false>(
        *forest, timed, sink, canvas,
        [](const Plot::BranchChainAttr &, float, float, float) {
          return Color4(Pixel(60000, 45000, 20000), 0.5f);
        },
        poses, sweep);
    HS_EXPECT_GT(frame_energy(canvas_pixels<W, H>(canvas)), uint64_t{0});

    std::vector<math::Vector> recorded;
    timed.template get<Trails>().flush_samples(
        [&](const math::Vector &v, float, float) { recorded.push_back(v); });
    for (const math::Vector &v : recorded) {
      float nearest = 2.0f;
      for (size_t i = 0; i + 1 < nodes.size(); ++i)
        nearest = std::min(nearest, edge_distance(v, nodes[i], nodes[i + 1]));
      HS_EXPECT_LE(nearest, TOLERANCE);
    }
    for (size_t i = 0; i < born; ++i) {
      HS_CONTEXT("node", static_cast<int>(i));
      float nearest = 2.0f;
      for (const math::Vector &v : recorded)
        nearest = std::min(nearest, (v - nodes[i]).length());
      HS_EXPECT_LE(nearest, TOLERANCE);
    }
  };

  {
    HS_CONTEXT("still world stages");
    Pipeline<W, H, Trails, AA> timed{Trails(8), AA()};
    expect_recorded.template operator()<4>(timed, nullptr, 0.0f);
  }
  {
    HS_CONTEXT("prepared poses");
    constexpr float SWEEP = 0.4f;
    math::Orientation<> orientation;
    orientation.push(
        math::make_rotation(math::Vector(0.6f, 0.0f, 0.8f), SWEEP));
    Spacetime::PoseTable poses;
    poses.bind(persistent_arena, W);
    poses.build(orientation);
    using Filter::World::Orient;
    using Timed = Pipeline<W, H, Trails, Orient, AA>;
    Timed steady{Trails(8), Orient(orientation), AA()};
    expect_recorded.template operator()<4>(steady, &poses, SWEEP);
    Timed walked{Trails(8), Orient(orientation), AA()};
    expect_recorded.template operator()<0>(walked, &poses, SWEEP);
  }
}

/** @brief Columns before a mid-frame birth reject its projected root. */
inline void test_branch_forest_column_time_gates_midframe_birth() {
  constexpr int W = 144, H = 72;
  using Forest = branch_forest_detail::TestForest<W>;
  using Surface = Spacetime::SamplingSurface<W>;
  const ScopedTemporalSampling sampling(true);
  ScratchScope persist_scope(persistent_arena);
  auto params = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::CONTINUOUS,
      Animation::BranchRootLayout::SCATTER);
  params.subdivisions = 0u;
  params.max_depth = 1u;
  params.noise_type = Animation::BranchNoiseType::NONE;
  params.spawn_rate = 16.0f / 1.5f;
  auto *forest = branch_forest_detail::grown_forest<Forest>(params, 2);

  const auto *older = forest->first_block();
  HS_EXPECT_TRUE(older != nullptr);
  if (!older)
    return;
  const auto *newborn = forest->next_block(older);
  HS_EXPECT_TRUE(newborn && newborn->run_count > 0u);
  if (!newborn || newborn->run_count == 0u)
    return;
  HS_EXPECT_NE(newborn->root_hue_u8, older->root_hue_u8);
  std::array<uint32_t, Animation::BRANCH_PLOT_RUN_NODES> births{};
  forest->decode_run_births(*newborn, 0u, births.data());
  const uint32_t start = forest->frame_start_q8();
  const uint32_t end = forest->frame_end_q8();
  HS_EXPECT_GT(births[0], start);
  HS_EXPECT_LT(births[0], end);
  const float birth_time =
      float(int64_t(births[0]) - start) / float(end - start);
  const math::Vector root = forest->read_plot_node(*newborn, 0u, 0u).pos();
  const float root_age =
      -static_cast<float>(births[0] - start) / Animation::BRANCH_TIME_SCALE;

  using AA = Filter::Screen::AntiAlias<W, H>;
  using Timed = Pipeline<W, H, Filter::World::Orient, AA>;
  constexpr int Y = H / 2;
  for (bool before_birth : {true, false}) {
    const int x = Surface::column_at(before_birth ? 0.25f : 0.75f);
    HS_CONTEXT("probe column", x);
    HS_EXPECT_EQ(Surface::time(x) < birth_time, before_birth);
    const auto pose =
        math::make_rotation(root, math::pixel_to_vector<W, H>(x, Y));
    const math::Orientation<> orientation(pose);
    Timed timed{Filter::World::Orient(orientation), AA{}};
    timed.init_storage(persistent_arena);
    Pipeline<W, H, AA> sink{AA{}};
    const auto probe = [&](bool gate) {
      StubEffect effect(W, H);
      Canvas canvas(effect);
      Plot::BranchForest::draw_column_time<W, H, 128, 32, 4, false>(
          *forest, timed, sink, canvas,
          [&](const Plot::BranchChainAttr &attr, float age, float, float time) {
            const bool visible = attr.root_hue_u8 == newborn->root_hue_u8 &&
                                 age == root_age &&
                                 (!gate || age + time >= 0.0f);
            return Color4(Pixel(60000, 45000, 20000), visible ? 1.0f : 0.0f);
          });
      int lit = 0;
      for (int col = x - 1; col <= x + 1; ++col) {
        HS_EXPECT_EQ(Surface::time(col) < birth_time, before_birth);
        for (int row = Y - 1; row <= Y + 1; ++row)
          lit += !is_black(canvas(col, row));
      }
      return lit;
    };
    const int visible_without_gate = probe(false);
    HS_EXPECT_GT(visible_without_gate, 0);
    HS_EXPECT_EQ(probe(true), before_birth ? 0 : visible_without_gate);
  }
}

/// Checks column-time visibility at the second Scan member in a growing run.
inline void test_scan_branch_forest_gates_second_member_birth() {
  constexpr int W = 288, H = 144;
  using FX = ForkFest<W, H>;
  using Surface = Spacetime::SamplingSurface<W>;
  const ScopedTemporalSampling sampling(true);
  ScratchScope persist_scope(persistent_arena);
  auto params = branch_configs::ROMANESCO_PARAMS;
  params.growth_speed = 8.0f;
  auto *forest = branch_forest_detail::grown_forest<FX::Forest>(params, 1);

  const auto *block = forest->first_block();
  HS_EXPECT_TRUE(block && block->is_scan());
  if (!block || !block->is_scan())
    return;
  const auto &run = forest->run_header(*block, 0);
  uint8_t first_end = 0u;
  uint8_t second_end = 0u;
  for (uint8_t i = 1u; i < run.node_count; ++i) {
    const auto node = forest->read_scan_node(*block, 0u, i);
    if (!node.base.member_end() && i + 1u < run.node_count)
      continue;
    if (first_end == 0u) {
      first_end = i;
    } else {
      second_end = i;
      break;
    }
  }
  HS_EXPECT_GT(second_end, first_end);
  if (second_end <= first_end)
    return;

  std::array<uint32_t, Animation::BRANCH_PLOT_RUN_NODES> births{};
  forest->decode_run_births(*block, 0u, births.data());
  const uint32_t frame_start = forest->frame_start_q8();
  const uint32_t frame_end = forest->frame_end_q8();
  HS_EXPECT_GT(births[first_end], frame_start);
  HS_EXPECT_LT(births[second_end], frame_end);
  const auto time_at = [&](uint8_t node) {
    return static_cast<float>(births[node] - frame_start) /
           static_cast<float>(frame_end - frame_start);
  };

  const math::Vector a =
      forest->read_scan_node(*block, 0u, first_end).base.pos();
  const math::Vector b =
      forest->read_scan_node(*block, 0u, second_end).base.pos();
  const math::Vector midpoint = (a + b).normalized();
  constexpr int y = H / 2;
  const Scan::BranchScanStyle style{params.line_width, params.width_taper,
                                    params.glow_intensity};
  const float life_frames =
      static_cast<float>(forest->run_life_q8(*block, run.generation())) /
      Animation::BRANCH_TIME_SCALE;
  const float after_first =
      std::lerp(time_at(first_end), time_at(second_end), 0.25f);
  for (bool before_birth : {true, false}) {
    const int x =
        Surface::column_at(before_birth ? 0.5f * time_at(first_end)
                                        : 0.5f * (1.0f + time_at(second_end)));
    HS_CONTEXT("probe column", x);
    const float max_age = (Surface::time(x) - after_first) / life_frames;
    const math::Orientation<1> orientation(
        math::make_rotation(midpoint, math::pixel_to_vector<W, H>(x, y)));
    StubEffect effect(W, H);
    Canvas canvas(effect);
    branch_forest_detail::HitRecorder<W, H> sink;
    Scan::BranchForest::draw<W, H>(
        *forest, sink, canvas, style,
        [&](Animation::BranchFadeCurve, float age, float, float, float root_hue,
            uint8_t generation, float) {
          const bool selected = root_hue == block->root_hue() &&
                                generation == run.generation() &&
                                (before_birth || age < max_age);
          return Color4(Pixel(60000, 40000, 20000), selected ? 1.0f : 0.0f);
        },
        &orientation);
    HS_EXPECT_EQ(sink.counts[size_t(y) * W + x] > 0, !before_birth);
  }
}

/** @brief A thin branch keeps its authored opacity through Mobius stretch. */
inline void test_scan_branch_forest_thin_profile_through_mobius() {
  constexpr int W = 96, H = 48;
  const ScopedTemporalSampling sampling(false);
  ScratchScope scope(persistent_arena);
  auto params = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::BURST, Animation::BranchRootLayout::EQUATOR);
  params.stroke = Animation::BranchStroke::SCAN;
  params.max_depth = 1u;
  params.branches = 1u;
  params.max_active_tips = 1u;
  params.subdivisions = 2u;
  params.fork_depth = 0u;
  params.span_arc = 0.28f;
  params.spawn_rate = 0.0f;
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          params, 16);

  const auto *block = forest->first_block();
  HS_EXPECT_TRUE(block && block->is_scan());
  if (!block || !block->is_scan())
    return;
  const math::Vector root = forest->read_scan_node(*block, 0u, 0u).base.pos();
  const math::Vector placed_root(0.6f, -0.8f, 0.0f);
  const math::Orientation<1> orientation(
      math::make_rotation(root, placed_root));
  constexpr float THIN_WIDTH = 0.3f;
  for (float dilation : {0.5f, 2.0f}) {
    const math::MobiusParams map(dilation, 0, 0, 0, 0, 0, 1, 0);
    Render::MobiusPlacement placement(map);
    placement.reset();
    const auto draw = [&](float width) {
      StubEffect effect(W, H);
      Canvas canvas(effect);
      Pipeline<W, H, Filter::World::Mobius> pipeline(placement);
      Scan::BranchForest::draw<W, H>(
          *forest, pipeline, canvas, Scan::BranchScanStyle{width, 0.0f, 0.0f},
          [](Animation::BranchFadeCurve, float, float, float, float, uint8_t,
             float) { return Color4(Pixel(60000, 0, 0), 1.0f); },
          &orientation);
      return canvas_pixels<W, H>(canvas);
    };

    const auto full = draw(1.0f);
    const auto thin = draw(THIN_WIDTH);
    const auto transform = placement.at(1.0f);
    HS_CONTEXT(dilation > 1.0f ? "magnification" : "minification");
    int found = 0;
    for (int y = 0; y < H; ++y) {
      for (int x = 0; x < W; ++x) {
        const int i = y * W + x;
        if (full[i].r < 1000)
          continue;
        const auto p = transform.to_local(math::pixel_to_vector<W, H>(x, y));
        const float stretch = transform.stretch_at_local(p);
        if ((dilation > 1.0f ? stretch <= 1.01f : stretch >= 0.99f))
          continue;
        ++found;
        HS_EXPECT_NEAR(static_cast<float>(thin[i].r), THIN_WIDTH * full[i].r,
                       2.0f);
      }
    }
    HS_EXPECT_GT(found, 0);
  }
}

/// Checks batched Scan pixels against the single-member draw order.
inline void test_scan_branch_forest_batched_growth_matches_single_members() {
  constexpr int W = 96, H = 48;
  using FX = ForkFest<W, H>;
  using DirectSink = Filter::Screen::DirectAntiAliasSink<W, H>;
  /// Selects single-member drawing with the direct sink implementation.
  struct SingleMemberSink : DirectSink {};

  const ScopedTemporalSampling sampling(true);
  ScratchScope storage(persistent_arena);
  const auto params = branch_configs::ROMANESCO_PARAMS;
  auto *forest = branch_forest_detail::grown_forest<FX::Forest>(params, 0);

  const Scan::BranchScanStyle style{params.line_width, params.width_taper,
                                    params.glow_intensity};
  const auto shade = [](Animation::BranchFadeCurve, float age, float noise,
                        float, float, uint8_t, float) {
    return Color4(Pixel(static_cast<uint16_t>(60000.0f * age),
                        static_cast<uint16_t>(60000.0f * noise), 20000));
  };

  bool saw_batch = false;
  for (int frame = 0; frame < 24; ++frame) {
    HS_CONTEXT("frame", frame);
    forest->advance(1.0f);
    const math::Orientation<1> orientation(
        math::make_rotation(math::Y_AXIS, 0.01f * frame));
    const auto render = [&](auto &sink, Scan::BranchScanDrawStats &stats) {
      StubEffect effect(W, H);
      effect.set_clip(0, H / 2, 0, W);
      Canvas canvas(effect);
      sink.prepare(canvas);
      Scan::BranchForest::draw<W, H>(*forest, sink, canvas, style, shade,
                                     &orientation, &stats);
      std::vector<Pixel> pixels;
      pixels.reserve(W * H / 2);
      for (int y = 0; y < H / 2; ++y)
        for (int x = 0; x < W; ++x)
          pixels.push_back(canvas(x, y));
      return pixels;
    };

    DirectSink paired_sink;
    SingleMemberSink single_sink;
    Scan::BranchScanDrawStats paired{}, single{};
    const auto paired_pixels = render(paired_sink, paired);
    const auto single_pixels = render(single_sink, single);
    HS_EXPECT_EQ(paired.expanded_members, single.expanded_members);
    HS_EXPECT_TRUE(paired_pixels == single_pixels);
    saw_batch |= paired.growing_draws < single.growing_draws;
  }
  HS_EXPECT_TRUE(saw_batch);
}

/** @brief Scan expands every live member once through nested joins and growth. */
inline void test_scan_branch_forest_owns_joined_members() {
  constexpr int W = 96, H = 48;
  using FX = ForkFest<W, H>;
  using Forest = FX::Forest;
  const ScopedTemporalSampling sampling(true);
  ScratchScope persist_scope(persistent_arena);
  auto params = branch_configs::RELAY_PARAMS;
  params.stroke = Animation::BranchStroke::SCAN;
  params.span_arc = 1.6f;
  params.growth_speed = 0.6f;
  params.speed_scale = 3.0f;
  auto *forest = branch_forest_detail::grown_forest<Forest>(params, 0);

  bool saw_nested_join = false;
  bool saw_growing_parent = false;
  bool saw_multiple_growing = false;
  for (int frame = 0; frame < 48; ++frame) {
    HS_CONTEXT("frame", frame);
    forest->advance(1.0f);
    const auto start = forest->frame_start_q8();
    const auto end = forest->frame_end_q8();
    uint32_t expected_members = 0;
    uint32_t expected_growing = 0;
    for (const auto *block = forest->first_block(); block;
         block = forest->next_block(block)) {
      if (!block->is_scan() || block->slot == 0xFFFFu)
        continue;
      struct RunMembers {
        int settled = 0;
        bool first_settled = false;
        int growing = 0;
        bool joined = false;
      };
      std::array<RunMembers, 256> runs{};
      for (uint8_t r = block->retired_count; r < block->run_count; ++r) {
        const auto &run = forest->run_header(*block, r);
        if (run.is_dead())
          continue;
        std::array<uint32_t, Animation::BRANCH_PLOT_RUN_NODES> births{};
        forest->decode_run_births(*block, r, births.data());
        uint32_t prev =
            run.owns_first() ? births[0] : Forest::run_start_q8(*block, run);
        const auto life = forest->run_life_q8(*block, run.generation());
        bool first = true;
        for (uint8_t k = run.owns_first() ? 1u : 0u; k < run.node_count; ++k) {
          const auto node = forest->read_scan_node(*block, r, k);
          if (!node.base.member_end() && k + 1u < run.node_count)
            continue;
          if (prev >= end)
            break;
          if (births[k] > start) {
            ++runs[r].growing;
            ++expected_growing;
            ++expected_members;
          } else if (Forest::fade_alpha(block->fade_curve(),
                                        float(start - births[k]) /
                                            float(life)) > 0.0f) {
            ++runs[r].settled;
            runs[r].first_settled |= first;
            ++expected_members;
          }
          prev = births[k];
          first = false;
        }
        saw_multiple_growing |= runs[r].growing > 1;
      }

      for (uint8_t r = block->retired_count; r < block->run_count; ++r) {
        if (forest->run_header(*block, r).is_dead())
          continue;
        const auto &group = forest->scan_group_record(*block, r);
        const auto *joins = forest->scan_joined_entries(*block, r);
        for (uint8_t j = 0; j < group.joined_cap; ++j) {
          const auto &entry = joins[j];
          if (entry.is_empty() || entry.is_block_slot() ||
              entry.index() < block->retired_count ||
              entry.index() >= block->run_count ||
              !runs[entry.index()].first_settled)
            continue;
          runs[entry.index()].joined = true;
          saw_growing_parent |= runs[r].growing && runs[r].settled == 0;
        }
      }
      for (uint8_t r = block->retired_count; r < block->run_count; ++r) {
        if (!runs[r].joined)
          continue;
        const auto &run = forest->run_header(*block, r);
        saw_nested_join |=
            run.parent_run < block->run_count && runs[run.parent_run].joined;
      }
    }

    StubEffect effect(W, H);
    Canvas canvas(effect);
    branch_forest_detail::HitRecorder<W, H> sink;
    const Scan::BranchScanStyle style{params.line_width, params.width_taper,
                                      params.glow_intensity};
    const auto stats = branch_forest_detail::draw_scan_color<W, H>(
        *forest, sink, canvas, style, Pixel(60000, 40000, 20000));
    HS_EXPECT_EQ(stats.expanded_members, expected_members);
    HS_EXPECT_EQ(stats.growing_draws, expected_growing);
  }
  HS_EXPECT_TRUE(saw_nested_join);
  HS_EXPECT_TRUE(saw_growing_parent);
  HS_EXPECT_TRUE(saw_multiple_growing);
}

/** @brief A forked child shares its settled first member with the parent group. */
inline void test_scan_branch_forest_joins_forked_child() {
  constexpr int W = 96, H = 48;
  using Forest = ForkFest<W, H>::Forest;
  const ScopedTemporalSampling sampling(true);
  ScratchScope storage(persistent_arena);
  auto params = branch_configs::RELAY_PARAMS;
  params.stroke = Animation::BranchStroke::SCAN;
  params.termination_chance = 0.0f;
  params.growth_speed = 4.0f;
  auto *forest = branch_forest_detail::grown_forest<Forest>(params, 0);

  const Scan::BranchScanStyle style{params.line_width, params.width_taper,
                                    params.glow_intensity};
  const auto draw = [&](auto &sink) {
    StubEffect effect(W, H);
    Canvas canvas(effect);
    return branch_forest_detail::draw_scan_color<W, H>(
        *forest, sink, canvas, style, Pixel(60000, 40000, 20000));
  };
  for (int frame = 0; frame < 144; ++frame) {
    forest->advance(1.0f);
    const auto start = forest->frame_start_q8();
    HS_CONTEXT("frame", frame);
    for (const auto *child = forest->first_block(); child;
         child = forest->next_block(child)) {
      const Animation::BranchBlockHeader *parent = nullptr;
      if (!child->is_live() || !child->is_scan() ||
          child->retired_count == 0u ||
          !forest->resolve_block_parent(*child, parent) || !parent->is_scan())
        continue;
      const auto &parent_run = forest->run_header(*parent, child->parent_run);
      if (parent_run.is_dead() || child->parent_node >= parent_run.node_count)
        continue;
      const auto &group = forest->scan_group_record(*parent, child->parent_run);
      const auto *entries =
          forest->scan_joined_entries(*parent, child->parent_run);
      const auto *joins_end = entries + group.joined_cap;
      const auto *entry =
          std::find_if(entries, joins_end, [&](const auto &join) {
            return join.is_block_slot() && join.index() == child->slot;
          });
      if (entry == joins_end)
        continue;
      for (uint8_t r = child->retired_count; r < child->run_count; ++r) {
        const auto &root = forest->run_header(*child, r);
        if (root.is_dead() || root.parent_run != 0xFFu || !root.owns_first() ||
            root.node_count < 2u)
          continue;
        std::array<uint32_t, Animation::BRANCH_PLOT_RUN_NODES> births{};
        forest->decode_run_births(*child, r, births.data());
        uint8_t first_end = 1u;
        while (first_end + 1u < root.node_count &&
               !forest->read_scan_node(*child, r, first_end).base.member_end())
          ++first_end;
        const auto life = forest->run_life_q8(*child, root.generation());
        if (births[first_end] > start || start - births[first_end] >= life)
          continue;

        branch_forest_detail::HitRecorder<W, H> joined, separate;
        const auto joined_stats = draw(joined);
        auto &mutable_entry =
            const_cast<Animation::BranchJoinedEntry &>(*entry);
        const auto saved = mutable_entry;
        mutable_entry.raw = 0xFFFFu;
        const auto separate_stats = draw(separate);
        mutable_entry = saved;
        HS_EXPECT_EQ(joined_stats.stale_joins_skipped,
                     separate_stats.stale_joins_skipped);
        HS_EXPECT_EQ(joined_stats.expanded_members,
                     separate_stats.expanded_members);
        HS_EXPECT_TRUE(joined.counts != separate.counts);
        return;
      }
    }
  }
  HS_EXPECT_TRUE(false);
}

/** @brief Clipped Scan draws retain joined children outside the parent band. */
inline void test_scan_branch_forest_joined_clip() {
  constexpr int W = 96, H = 48;
  using Forest = ForkFest<W, H>::Forest;
  const ScopedTemporalSampling sampling(true);
  ScratchScope storage(persistent_arena);
  auto params = branch_configs::RELAY_PARAMS;
  params.stroke = Animation::BranchStroke::SCAN;
  params.subdivisions = 2u;
  params.growth_speed = 4.0f;
  auto *forest = branch_forest_detail::grown_forest<Forest>(params, 0);

  bool saw_outside = false;
  for (int frame = 1; frame <= 24; ++frame) {
    forest->advance(1.0f);
    if (frame % 6 != 0)
      continue;
    HS_CONTEXT("frame", frame);
    const auto full = branch_forest_detail::expect_scan_row_band_parity<W, H>(
        *forest, {1.0f, 0.0f, 0.0f});

    const auto start = forest->frame_start_q8();
    for (const auto *block = forest->first_block(); block;
         block = forest->next_block(block)) {
      const Animation::BranchBlockHeader *parent = nullptr;
      if (!block->is_live() || !block->is_scan() ||
          !forest->resolve_block_parent(*block, parent) ||
          block->parent_run < parent->retired_count ||
          block->parent_run >= parent->run_count ||
          forest->run_header(*parent, block->parent_run).is_dead())
        continue;
      const auto run = forest->scan_run(*parent, block->parent_run);
      if (!branch_forest_detail::joined_to_parent(run, block->slot))
        continue;
      constexpr float PAD =
          math::PI_F / H + SDF::BOUNDS_MARGIN + Animation::detail::LAT_QUANTUM;
      const auto rows = SDF::phi_bounds_to_rows<H>(
          math::PI_F * 0.5f -
              Animation::detail::decode_lat_i16(run.group.lat_max_i16) - PAD,
          math::PI_F * 0.5f -
              Animation::detail::decode_lat_i16(run.group.lat_min_i16) + PAD);

      for (uint8_t r = block->retired_count; r < block->run_count; ++r) {
        const auto &child = forest->run_header(*block, r);
        if (child.is_dead() || child.is_continuation() ||
            child.parent_run != 0xFFu)
          continue;
        std::array<uint32_t, Animation::BRANCH_PLOT_RUN_NODES> births{};
        forest->decode_run_births(*block, r, births.data());
        const auto life = forest->run_life_q8(*block, child.generation());
        for (uint8_t k = child.owns_first() ? 1u : 0u; k < child.node_count;
             ++k) {
          const auto node = forest->read_scan_node(*block, r, k).base;
          if (!node.member_end() && k + 1u < child.node_count)
            continue;
          if (births[k] > start || start - births[k] >= life)
            break;
          const auto pc = math::vector_to_pixel<W, H>(node.pos());
          const auto [x, y] = branch_forest_detail::nearest_pixel<W, H>(pc);
          saw_outside |=
              (y < rows.y_min || y > rows.y_max) && full[y * W + x] > 0;
          break;
        }
        break;
      }
    }
  }
  HS_EXPECT_TRUE(saw_outside);
}

/** @brief A joined child's single-member first run and its continuation shade
 *         no pixel twice. */
inline void test_scan_branch_forest_joined_continuation_split() {
  constexpr int W = 192, H = 96;
  const ScopedTemporalSampling sampling(true);
  ScratchScope storage(persistent_arena);
  auto p = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::BURST, Animation::BranchRootLayout::EQUATOR);
  p.stroke = Animation::BranchStroke::SCAN;
  p.max_depth = 2u;
  p.branch_angle_rad = 1.2f;
  p.span_arc = 0.8f;
  p.fork_scale = 1.0f;
  p.speed_scale = 1.0f;
  p.subdivisions = 0u;
  p.fork_depth = 0u;
  p.jaggedness = 0.0f;
  p.growth_speed = 2.0f;
  p.spawn_rate = 0.0f;
  p.fade_seconds = 10.0f;
  p.fork_ttl = 1.0f;
  p.noise_type = Animation::BranchNoiseType::NONE;
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          p, 0);

  constexpr float NEIGHBORHOOD = 0.15f;
  int joints = 0;
  for (int frame = 0; frame < 48; ++frame) {
    HS_CONTEXT("frame", frame);
    forest->advance(1.0f);
    StubEffect effect(W, H);
    Canvas canvas(effect);
    branch_forest_detail::HitRecorder<W, H> hits;
    branch_forest_detail::draw_scan_color<W, H>(
        *forest, hits, canvas, {2.4f, 0.0f, 1.0f}, Pixel(60000, 40000, 20000));
    for (const auto *child = forest->first_block(); child;
         child = forest->next_block(child)) {
      const Animation::BranchBlockHeader *parent = nullptr;
      if (!forest->resolve_block_parent(*child, parent))
        continue;
      const auto run = forest->scan_run(*parent, child->parent_run);
      if (!branch_forest_detail::joined_to_parent(run, child->slot))
        continue;
      for (uint8_t r = 1u; r < child->run_count; ++r) {
        const auto &next = forest->run_header(*child, r);
        if (!next.is_continuation() || next.parent_run != 0u ||
            next.node_count == 0u ||
            forest->run_start_q8(*child, next) >= forest->frame_start_q8())
          continue;
        const auto first = forest->scan_run(*child, 0u);
        const uint8_t last = first.node_count - 1u;
        bool single = true;
        for (uint8_t k = 1u; k < last; ++k)
          single &= !first.node(k).base.member_end();
        if (!single)
          continue;
        ++joints;
        const auto joint = first.node(last).base.pos();
        for (int y = 0; y < H; ++y)
          for (int x = 0; x < W; ++x)
            if (math::dot(math::pixel_to_vector<W, H>(x, y), joint) >
                cosf(NEIGHBORHOOD))
              HS_EXPECT_LE(hits.counts[y * W + x], 1);
      }
    }
  }
  HS_EXPECT_GT(joints, 0);
}

/** @brief A full-width relay graft keeps its rows when its thinner parent run
 *         misses the clip band. */
inline void test_scan_branch_forest_wide_graft_clip() {
  constexpr int W = 96, H = 48;
  const ScopedTemporalSampling sampling(true);
  ScratchScope storage(persistent_arena);
  auto p = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::RELAY, Animation::BranchRootLayout::SINGLE);
  p.stroke = Animation::BranchStroke::SCAN;
  p.max_depth = 9u;
  p.branches = 1u;
  p.branch_angle_rad = 0.1f;
  p.span_arc = 0.4f;
  p.fork_scale = 1.0f;
  p.speed_scale = 1.0f;
  p.subdivisions = 0u;
  p.fork_depth = 0u;
  p.jaggedness = 0.0f;
  p.growth_speed = 1.5f;
  p.fade_seconds = 10.0f;
  p.fork_ttl = 1.0f;
  p.noise_type = Animation::BranchNoiseType::NONE;
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          p, 0);

  int grafts = 0;
  for (int frame = 1; frame <= 64; ++frame) {
    forest->advance(1.0f);
    if (frame < 44 || frame % 4 != 0)
      continue;
    HS_CONTEXT("frame", frame);
    for (const auto *block = forest->first_block(); block;
         block = forest->next_block(block)) {
      const Animation::BranchBlockHeader *parent = nullptr;
      if (block->retired_count == 0u &&
          forest->resolve_block_parent(*block, parent) &&
          block->parent_run >= parent->retired_count)
        grafts += forest->run_header(*block, 0u).generation() <
                  forest->run_header(*parent, block->parent_run).generation();
    }
    branch_forest_detail::expect_scan_row_band_parity<W, H>(
        *forest, {5.0f, 0.78f, 1.5f});
  }
  HS_EXPECT_GT(grafts, 0);
}

/** @brief A folded Levy branch covers every settled member midpoint. */
inline void test_scan_branch_forest_folded_run_coverage() {
  constexpr int W = 96, H = 48;
  const ScopedTemporalSampling sampling(true);
  ScratchScope storage(persistent_arena);
  auto p = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::BURST, Animation::BranchRootLayout::EQUATOR);
  p.stroke = Animation::BranchStroke::SCAN;
  p.max_depth = 1u;
  p.branches = 1u;
  p.fork_depth = 0u;
  p.midpoint_mode = Animation::BranchMidpointMode::LEVY;
  p.noise_type = Animation::BranchNoiseType::NONE;
  p.subdivisions = 5u;
  p.jaggedness = 0.5f;
  p.roughness = 1.0f;
  p.smoothing = 1.0f;
  p.interval_jitter = 0.0f;
  p.span_arc = 0.75f;
  p.growth_speed = 8.0f;
  p.spawn_rate = 0.0f;
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          p, 0);
  forest->advance(36.0f);
  forest->advance(1.0f);

  StubEffect effect(W, H);
  Canvas canvas(effect);
  branch_forest_detail::HitRecorder<W, H> hits;
  const auto stats = branch_forest_detail::draw_scan_color<W, H>(
      *forest, hits, canvas, {1.0f, 0.0f, 0.0f}, Pixel(60000, 40000, 20000));
  HS_EXPECT_GT(stats.groups_drawn, 1u);
  HS_EXPECT_EQ(stats.growing_draws, 0u);
  uint32_t checked = 0u;
  for (const auto *block = forest->first_block(); block;
       block = forest->next_block(block)) {
    for (uint8_t r = block->retired_count; r < block->run_count; ++r) {
      HS_CONTEXT("run", r);
      const auto run = forest->scan_run(*block, r);
      auto start = run.node(0u).base.pos();
      for (uint8_t k = 1u; k < run.node_count; ++k) {
        const auto node = run.node(k).base;
        if (!node.member_end())
          continue;
        HS_CONTEXT("member end", k);
        const auto mid = (start + node.pos()).normalized();
        const auto pc = math::vector_to_pixel<W, H>(mid);
        const auto [x, y] = branch_forest_detail::nearest_pixel<W, H>(pc);
        HS_EXPECT_GT(hits.counts[y * W + x], 0);
        ++checked;
        start = node.pos();
      }
    }
  }
  HS_EXPECT_EQ(checked, stats.expanded_members);
}

/** @brief An isolated group shades each pixel at most once. */
inline void test_scan_branch_forest_isolated_single_shading() {
  constexpr int W = 96, H = 48;
  const ScopedTemporalSampling sampling(true);
  ScratchScope persist_scope(persistent_arena);
  auto *forest = branch_forest_detail::isolated_scan_group<W>();
  branch_forest_detail::HitRecorder<W, H> full;
  HS_EXPECT_EQ(branch_forest_detail::record_isolated_group(*forest, H, full)
                   .groups_drawn,
               1u);
  HS_EXPECT_GT(full.total_plots, 0);
  HS_EXPECT_LE(*std::max_element(full.counts.begin(), full.counts.end()), 1);
}

/** @brief A polar clip culls the isolated group. */
inline void test_scan_branch_forest_isolated_polar_cull() {
  constexpr int W = 96, H = 48;
  const ScopedTemporalSampling sampling(true);
  ScratchScope persist_scope(persistent_arena);
  auto *forest = branch_forest_detail::isolated_scan_group<W>();
  branch_forest_detail::HitRecorder<W, H> polar;
  const auto clipped =
      branch_forest_detail::record_isolated_group(*forest, 3, polar);
  HS_EXPECT_EQ(polar.total_plots, 0);
  HS_EXPECT_EQ(clipped.expanded_members, 0u);
  HS_EXPECT_GT(clipped.groups_culled, 0u);
}

/** @brief A drifting column basis preserves clipped band coverage. */
inline void test_scan_branch_forest_isolated_band_parity() {
  constexpr int W = 96, H = 48;
  const ScopedTemporalSampling sampling(true);
  ScratchScope persist_scope(persistent_arena);
  auto *forest = branch_forest_detail::isolated_scan_group<W>();
  Scan::ColumnBasisTable<W, H> table;
  auto time = table.prepare(math::Quaternion(), math::Quaternion(), true);
  constexpr int ROWS = H / 3;
  int northern_hits = 0;
  for (float turn : {-1.2f, 1.2f}) {
    time.drift = math::Z_AXIS * turn;
    branch_forest_detail::HitRecorder<W, H> all, band;
    branch_forest_detail::record_isolated_group(*forest, H, all, &time);
    branch_forest_detail::record_isolated_group(*forest, ROWS, band, &time);
    for (int i = 0; i < ROWS * W; ++i) {
      HS_EXPECT_EQ(band.counts[i], all.counts[i]);
      northern_hits += all.counts[i];
    }
  }
  HS_EXPECT_GT(northern_hits, 0);
}

/** @brief A stationary orientation ignores canvas drift. */
inline void test_scan_branch_forest_isolated_stationary_orientation() {
  constexpr int W = 96, H = 48;
  const ScopedTemporalSampling sampling(true);
  ScratchScope persist_scope(persistent_arena);
  auto *forest = branch_forest_detail::isolated_scan_group<W>();
  Scan::ColumnBasisTable<W, H> table;
  auto time = table.prepare(math::Quaternion(), math::Quaternion(), true);
  time.drift = math::Z_AXIS * 1.2f;
  const Scan::BranchScanStyle style{2.4f, 0.78f, 1.0f};
  const math::Orientation<1> stationary;
  const auto record_stationary = [&](const Scan::ColumnBasis *basis) {
    StubEffect effect(W, H);
    Canvas canvas(effect);
    std::optional<Scan::ColumnBasisScope> installed;
    if (basis)
      installed.emplace(canvas, *basis);
    branch_forest_detail::HitRecorder<W, H> sink;
    const auto shade = [](Animation::BranchFadeCurve, float, float, float,
                          float, uint8_t, float) {
      return Color4(Pixel(60000, 40000, 20000), 1.0f);
    };
    Scan::BranchForest::draw<W, H>(*forest, sink, canvas, style, shade,
                                   &stationary);
    return sink;
  };
  const auto held = record_stationary(nullptr);
  const auto held_with_canvas_time = record_stationary(&time);
  HS_EXPECT_GT(held.total_plots, 0);
  for (size_t i = 0; i < held.counts.size(); ++i)
    HS_EXPECT_EQ(held_with_canvas_time.counts[i], held.counts[i]);
}

/** @brief Adjacent runs share a turn bisector without double shading during
 *         growth and after settling. */
inline void test_scan_branch_forest_run_joint() {
  constexpr int W = 96, H = 48;
  const ScopedTemporalSampling sampling(true);
  ScratchScope persist_scope(persistent_arena);
  auto *forest = persistent_arena.make<branch_forest_detail::TestForest<W>>();
  forest->init(persistent_arena, 16.0f);

  auto p2 = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::BURST, Animation::BranchRootLayout::EQUATOR);
  p2.stroke = Animation::BranchStroke::SCAN;
  p2.seeds = 1u;
  p2.max_depth = 1u;
  p2.branches = 1u;
  p2.max_active_tips = 1u;
  p2.subdivisions = 3u;
  p2.fork_depth = 0u;
  p2.noise_type = Animation::BranchNoiseType::NONE;
  p2.jaggedness = 0.0f;
  p2.span_arc = 0.75f;
  p2.seed = 6u;
  p2.growth_speed = 5.0f;
  p2.fade_seconds = 10.0f;
  p2.spawn_rate = 0.0f;
  forest->set_scan_limits(5u, 2u, 0u);
  forest->regrow(p2);
  StubEffect effect(W, H);
  Canvas canvas(effect);
  Scan::BranchScanStyle style{2.2f, 0.85f, 1.0f};
  bool crossed_joint = false;
  for (int f = 0; f < 16; ++f) {
    HS_CONTEXT("growth frame", f);
    forest->advance(1.0f);
    branch_forest_detail::HitRecorder<W, H> rec;
    const auto stats = branch_forest_detail::draw_scan_color<W, H>(
        *forest, rec, canvas, style, Pixel(60000, 40000, 20000));
    const auto *block = forest->first_block();
    if (block && block->run_count > 1u) {
      const auto &next = forest->run_header(*block, 1u);
      const auto birth = forest->run_start_q8(*block, next);
      if (next.is_continuation() && forest->frame_start_q8() < birth &&
          birth < forest->frame_end_q8()) {
        crossed_joint = true;
        HS_EXPECT_GE(stats.growing_draws, 2u);
        HS_EXPECT_GT(rec.total_plots, 0);
      }
    }
    if (f == 15)
      HS_EXPECT_GE(stats.groups_drawn, 2u);
    HS_EXPECT_LE(*std::max_element(rec.counts.begin(), rec.counts.end()), 1);
  }
  HS_EXPECT_TRUE(crossed_joint);
}

/** @brief A joined relay child that dies before its parent is skipped. */
inline void test_scan_branch_forest_stale_join() {
  constexpr int W = 96, H = 48;
  const ScopedTemporalSampling sampling(true);
  ScratchScope persist_scope(persistent_arena);
  auto pr = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::RELAY, Animation::BranchRootLayout::EQUATOR);
  pr.stroke = Animation::BranchStroke::SCAN;
  pr.seeds = 1u;
  pr.branches = 1u;
  pr.max_active_tips = 2u;
  pr.max_depth = 2u;
  pr.subdivisions = 1u;
  pr.fork_depth = 0u;
  pr.fork_ttl = 0.15f;
  pr.fade_seconds = 6.0f;
  pr.growth_speed = 4.0f;
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          pr, 45);
  StubEffect effect(W, H);
  Canvas canvas(effect);
  Pipeline<W, H> sink{};
  Scan::BranchScanStyle style{2.0f, 0.78f, 1.0f};
  const auto stats = branch_forest_detail::draw_scan_color<W, H>(
      *forest, sink, canvas, style, Pixel(50000, 50000, 50000));
  HS_EXPECT_GT(stats.groups_drawn, 0u);
  HS_EXPECT_GT(stats.stale_joins_skipped, 0u);
}

/** @brief Retained Scan strokes and new Plot strokes both render during a
 *         stroke transition. */
inline void test_scan_branch_forest_plot_transition() {
  constexpr int W = 96, H = 48;
  const ScopedTemporalSampling sampling(true);
  ScratchScope persist_scope(persistent_arena);
  auto p = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::CONTINUOUS,
      Animation::BranchRootLayout::EQUATOR);
  p.stroke = Animation::BranchStroke::SCAN;
  p.seeds = 2u;
  p.subdivisions = 3u;
  p.fork_depth = 2u;
  p.fade_seconds = 10.0f;
  auto *forest =
      branch_forest_detail::grown_forest<branch_forest_detail::TestForest<W>>(
          p, 10);

  auto p_plot = p;
  p_plot.stroke = Animation::BranchStroke::PLOT;
  p_plot.subdivisions = 0u;
  forest->commit_structural(p_plot);
  forest->advance(1.0f);

  using AA = Filter::Screen::AntiAlias<W, H>;
  StubEffect effect(W, H);
  Canvas canvas(effect);
  Pipeline<W, H, AA> sink{AA()};
  Scan::BranchScanStyle style{2.3f, 0.75f, 1.0f};
  const auto stats = branch_forest_detail::draw_scan_color<W, H>(
      *forest, sink, canvas, style, Pixel(20000, 60000, 30000));
  HS_EXPECT_GT(stats.groups_drawn, 0u);
  const std::vector<Pixel> scan_pixels = canvas_pixels<W, H>(canvas);
  HS_EXPECT_GT(frame_energy(scan_pixels), uint64_t{0});
  Plot::BranchForest::draw_column_time<W, H, 128, 32, 4, false>(
      *forest, sink, sink, canvas,
      [&](const Plot::BranchChainAttr &attr, float age_start, float,
          float time) {
        const float age = age_start + time;
        if (age < 0.0f || age >= attr.life_frames)
          return Color4(Pixel(), 0.0f);
        return Color4(Pixel(60000, 20000, 40000), 1.0f);
      });
  const std::vector<Pixel> dual_px = canvas_pixels<W, H>(canvas);
  HS_EXPECT_GT(frame_energy(dual_px), frame_energy(scan_pixels));
}

/** @brief On a flat surface, Scan strokes shade at the frame end in every
 *         column: turning the forest by a quarter canvas shifts each pixel's
 *         age with it. */
inline void test_scan_branch_forest_flat_surface_ages_column_invariant() {
  constexpr int W = 96, H = 48;
  constexpr int SHIFT = W / 4;
  using FX = ForkFest<W, H>;
  const ScopedTemporalSampling sampling(false);
  ScratchScope persist_scope(persistent_arena);
  auto params = branch_configs::RELAY_PARAMS;
  params.stroke = Animation::BranchStroke::SCAN;
  auto *forest = branch_forest_detail::grown_forest<FX::Forest>(params, 24);

  const math::Vector probe = math::pixel_to_vector<W, H>(10, H / 2);
  const auto turned_column = [&](float angle) {
    const math::RotationMatrix m(math::make_rotation(math::Y_AXIS, angle));
    return math::vector_to_pixel<W, H>(m.apply(probe)).x;
  };
  float angle = 2.0f * math::PI_F * SHIFT / W;
  if (std::fabs(turned_column(angle) - (10 + SHIFT)) > 0.5f)
    angle = -angle;
  HS_EXPECT_NEAR(turned_column(angle), 10.0f + SHIFT, 0.1f);

  const Scan::BranchScanStyle style{params.line_width, params.width_taper,
                                    params.glow_intensity};
  const auto age_red = [](Animation::BranchFadeCurve, float age_norm, float,
                          float, float, uint8_t, float) {
    return Color4(
        Pixel(static_cast<uint16_t>(hs::clamp(age_norm, 0.0f, 1.0f) * 65535.0f),
              0, 0),
        1.0f);
  };
  const auto render = [&](float turn) {
    StubEffect effect(W, H);
    Canvas canvas(effect);
    branch_forest_detail::RedRecorder<W, H> sink;
    const math::Orientation<1> orientation(
        math::make_rotation(math::Y_AXIS, turn));
    Scan::BranchForest::draw<W, H>(*forest, sink, canvas, style, age_red,
                                   &orientation);
    return sink.red;
  };
  const std::vector<int> still = render(0.0f);
  const std::vector<int> turned = render(angle);

  // The longest lifetime gives the smallest red shift for half a frame.
  constexpr int MAX_RED_DIFF = 64;
  int compared = 0;
  int mismatched = 0;
  for (int y = 0; y < H; ++y) {
    for (int x = 0; x < W; ++x) {
      const int a = still[size_t(y) * W + x];
      const int b = turned[size_t(y) * W + (x + SHIFT) % W];
      if (a < 0 || b < 0)
        continue;
      ++compared;
      mismatched += std::abs(a - b) > MAX_RED_DIFF;
    }
  }
  HS_EXPECT_GT(compared, 50);
  HS_EXPECT_EQ(mismatched, 0);
}

} // namespace plot_scan_tests
} // namespace hs_test
