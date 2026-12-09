/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Plot::BranchForest frame-time and column-time tests.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

#include "core/animation/branch_growth.h"
#include "core/render/plot/branch_forest.h"
#include "core/render/scan/branch_forest.h"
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
    const int ix = math::fast_wrap(static_cast<int>(std::lroundf(x)), W);
    const int iy = std::clamp(static_cast<int>(std::lroundf(y)), 0, H - 1);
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
  return std::vector<Pixel>(canvas.data(), canvas.data() + W * H);
}

} // namespace branch_forest_detail

/** @brief Frame-time clip-banded draws equal the unclipped draw inside each band. */
inline void test_branch_forest_frame_time_clip_band_parity() {
  constexpr int W = 96, H = 48;
  const ScopedTemporalSampling sampling(false);

  ScratchScope persist_scope(persistent_arena);
  auto *forest = persistent_arena.make<branch_forest_detail::TestForest<W>>();
  forest->init(persistent_arena, 16.0f);
  forest->regrow(branch_forest_detail::make_test_params());
  for (int i = 0; i < 18; ++i)
    forest->advance(1.0f);

  const auto full =
      branch_forest_detail::render_frame_time_pixels<W, H>(*forest);
  size_t full_lit = 0;
  for (const Pixel &p : full)
    full_lit += !is_black(p);
  HS_EXPECT_GT(full_lit, size_t{20});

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
  auto *forest = persistent_arena.make<branch_forest_detail::TestForest<W>>();
  forest->init(persistent_arena, 16.0f);
  auto p = branch_forest_detail::make_test_params();
  p.subdivisions = 5u;
  p.jaggedness = 0.05f;
  forest->regrow(p);
  for (int i = 0; i < 20; ++i)
    forest->advance(1.0f);

  const auto whole =
      branch_forest_detail::render_frame_time_pixels<W, H, 64>(*forest);
  const auto split =
      branch_forest_detail::render_frame_time_pixels<W, H, 4>(*forest);
  HS_EXPECT_EQ(whole, split);
}

/** @brief Every visible root, single-node chain, and unresolved fork plots once. */
inline void test_branch_forest_every_visible_node_plotted_once() {
  constexpr int W = 144, H = 72;
  const ScopedTemporalSampling sampling(false);
  ScratchScope persist_scope(persistent_arena);
  auto *forest = persistent_arena.make<branch_forest_detail::TestForest<W>>();
  forest->init(persistent_arena, 16.0f);
  auto p = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::CONTINUOUS,
      Animation::BranchRootLayout::SINGLE);
  p.seeds = 1u;
  p.subdivisions = 2u;
  p.fork_depth = 1u;
  p.jaggedness = 0.25f;
  p.midpoint_fork = 1.0f;
  p.branches = 2u;
  p.max_depth = 2u;
  p.fade_curve = Animation::BranchFadeCurve::CRISP;
  p.fade_seconds = 1.0f;
  p.growth_speed = 1.2f;
  p.noise_type = Animation::BranchNoiseType::NONE;
  forest->regrow(p);
  for (int i = 0; i < 6; ++i)
    forest->advance(1.0f);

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

  // Isolated 1-node chain: single root at its exact birth tick plots once.
  auto single_p = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::BURST, Animation::BranchRootLayout::SINGLE);
  single_p.seeds = 1u;
  single_p.subdivisions = 0u;
  single_p.branches = 1u;
  single_p.max_depth = 1u;
  single_p.growth_speed = 0.05f;
  single_p.spawn_rate = 0.2f;
  single_p.noise_type = Animation::BranchNoiseType::NONE;
  forest->regrow(single_p);
  const auto *b0 = forest->first_block();
  HS_EXPECT_TRUE(b0 != nullptr);
  if (b0) {
    uint32_t births[64]{};
    forest->decode_run_births(*b0, 0u, births);
    HS_EXPECT_TRUE(forest->run_header(*b0, 0u).node_count == 1u ||
                   births[1] > births[0]);
    const auto pn0 = forest->read_plot_node(*b0, 0u, 0u);
    const math::PixelCoords pc0 = math::vector_to_pixel<W, H>(pn0.pos());
    const int rx = math::fast_wrap(static_cast<int>(std::lroundf(pc0.x)), W);
    const int ry = std::clamp(static_cast<int>(std::lroundf(pc0.y)), 0, H - 1);

    HitRec one_rec{};
    {
      StubEffect effect(W, H);
      Canvas canvas(effect);
      Plot::BranchChainMeta bound{};
      auto bind = [&](const Plot::BranchChainMeta &m) { bound = m; };
      auto shader = [&](const math::Vector &, Fragment &f) {
        f.color = Color4(Pixel(65535, 65535, 65535), 0.5f);
      };
      Plot::BranchForest::draw_frame_time<W, H, 64, false>(
          *forest, one_rec, canvas, bind, shader, births[0]);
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
  auto *forest = persistent_arena.make<branch_forest_detail::TestForest<W>>();
  forest->init(persistent_arena, 16.0f);
  auto p = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::CONTINUOUS,
      Animation::BranchRootLayout::SINGLE);
  p.seeds = 1u;
  p.subdivisions = 0u;
  p.branches = 1u;
  p.max_depth = 1u;
  p.growth_speed = 1.5f;
  p.noise_type = Animation::BranchNoiseType::NONE;
  forest->regrow(p);
  for (int i = 0; i < 6; ++i)
    forest->advance(1.0f);

  const uint32_t t_start = forest->frame_start_q8();
  const uint32_t t_end = forest->frame_end_q8();
  const uint32_t t_mid = t_start + (t_end - t_start) / 2u;

  auto lit_count = [&](uint32_t eq8) {
    const auto pix =
        branch_forest_detail::render_frame_time_pixels<W, H>(*forest, eq8);
    size_t c = 0;
    for (const Pixel &px : pix)
      c += !is_black(px);
    return c;
  };
  const size_t c0 = lit_count(t_start);
  const size_t c1 = lit_count(t_mid);
  const size_t c2 = lit_count(t_end);
  HS_EXPECT_LE(c0, c1);
  HS_EXPECT_LE(c1, c2);
  HS_EXPECT_GT(c2, c0);
}

/** @brief Zero-spin column-time matches frame-time within one AA step. */
inline void test_branch_forest_column_time_zero_spin_matches_frame_time() {
  constexpr int W = 96, H = 48;
  ScratchScope persist_scope(persistent_arena);
  auto *forest = persistent_arena.make<branch_forest_detail::TestForest<W>>();
  forest->init(persistent_arena, 16.0f);
  auto p = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::BURST, Animation::BranchRootLayout::EQUATOR);
  p.seeds = 2u;
  p.subdivisions = 0u;
  p.branches = 1u;
  p.max_depth = 1u;
  p.spawn_rate = 0.2f;
  p.growth_speed = 1.6f;
  p.fade_curve = Animation::BranchFadeCurve::CRISP;
  p.fade_seconds = 16.0f;
  p.noise_type = Animation::BranchNoiseType::NONE;
  forest->regrow(p);
  // Advance past initial growth settle while CRISP fade remains flat at 1.0.
  for (int i = 0; i < 12; ++i)
    forest->advance(1.0f);
  HS_EXPECT_EQ(forest->stats().growing_chains, uint32_t{0});

  std::vector<Pixel> ft;
  {
    const ScopedTemporalSampling sampling(false);
    ft = branch_forest_detail::render_frame_time_pixels<W, H>(*forest);
  }

  std::vector<Pixel> ct;
  {
    const ScopedTemporalSampling sampling(true);
    using AA = Filter::Screen::AntiAlias<W, H>;
    StubEffect effect(W, H);
    Canvas canvas(effect);
    Pipeline<W, H, AA> pipeline{AA()};
    auto col_shade = [&](const Plot::BranchChainAttr &attr, float age_start,
                         float, float time) {
      const float a = branch_forest_detail::chain_alpha<
          branch_forest_detail::TestForest<W>>(
          age_start + time, attr.life_frames, attr.fade_curve());
      return Color4(Pixel(60000, 32000, 12000), a);
    };
    Plot::BranchForest::draw_column_time<W, H, 128, 32, 4, false>(
        *forest, pipeline, pipeline, canvas, col_shade);
    ct.assign(canvas.data(), canvas.data() + W * H);
  }

  // Fixed pre-run bound: at most 1 AA step / pixel for steady edges.
  constexpr int MAX_CHANNEL_DIFF = 16384;
  int exceeded = 0;
  for (size_t i = 0; i < ft.size(); ++i) {
    const int dr = std::abs(int(ft[i].r) - int(ct[i].r));
    const int dg = std::abs(int(ft[i].g) - int(ct[i].g));
    const int db = std::abs(int(ft[i].b) - int(ct[i].b));
    if (dr > MAX_CHANNEL_DIFF || dg > MAX_CHANNEL_DIFF || db > MAX_CHANNEL_DIFF)
      ++exceeded;
  }
  HS_EXPECT_LE(exceeded, 4);
}

/** @brief Spinning column-time matches frozen column reference, respects birth gate & continuity, and runs Mobius fallback. */
inline void test_branch_forest_column_time_spin_growth_and_mobius() {
  constexpr int W = 144, H = 72;
  const ScopedTemporalSampling sampling(true);
  ScratchScope persist_scope(persistent_arena);
  auto *forest = persistent_arena.make<branch_forest_detail::TestForest<W>>();
  forest->init(persistent_arena, 16.0f);
  auto p = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::CONTINUOUS,
      Animation::BranchRootLayout::SINGLE);
  p.seeds = 1u;
  p.subdivisions = 0u;
  p.branches = 1u;
  p.max_depth = 1u;
  p.growth_speed = 2.0f;
  p.fade_curve = Animation::BranchFadeCurve::CRISP;
  p.fade_seconds = 10.0f;
  p.noise_type = Animation::BranchNoiseType::NONE;
  forest->regrow(p);
  for (int f = 0; f < 5; ++f)
    forest->advance(1.0f);

  // Spin + settled match against a frozen per-column orientation oracle.
  {
    math::Orientation<> orient(math::Quaternion{});
    orient.push(math::make_rotation(math::Y_AXIS, 0.25f));
    using AA = Filter::Screen::AntiAlias<W, H>;
    using TimedPipe = Pipeline<W, H, Filter::World::Orient, AA>;
    TimedPipe timed{Filter::World::Orient(orient), AA()};
    timed.init_storage(persistent_arena);
    Pipeline<W, H, AA> sink{AA()};

    auto col_shade = [&](const Plot::BranchChainAttr &attr, float age_start,
                         float, float time) {
      const float a = branch_forest_detail::chain_alpha<
          branch_forest_detail::TestForest<W>>(
          age_start + time, attr.life_frames, attr.fade_curve());
      return Color4(Pixel(60000, 45000, 20000), a);
    };
    std::vector<Pixel> frame1;
    {
      StubEffect effect(W, H);
      Canvas canvas(effect);
      Plot::BranchForest::draw_column_time<W, H, 128, 32, 4, false>(
          *forest, timed, sink, canvas, col_shade);
      frame1.assign(canvas.data(), canvas.data() + W * H);
    }
    const uint64_t energy = frame_energy(frame1);
    HS_EXPECT_GT(energy, uint64_t{0});

    // Frozen column reference: each column col sees rigid pose at t(col).
    int mismatched_cols = 0;
    int reference_lit = 0;
    for (int col = 0; col < W; ++col) {
      const float col_t = Spacetime::SamplingSurface<W>::time(col);
      StubEffect ref_fx(W, H);
      ref_fx.set_clip(0, H, col, col + 1);
      Canvas ref_cv(ref_fx);
      Pipeline<W, H, AA> ref_pipe{AA()};
      const uint32_t eval_q8 =
          forest->frame_start_q8() +
          static_cast<uint32_t>(std::lroundf(
              col_t * static_cast<float>(forest->frame_end_q8() -
                                         forest->frame_start_q8())));
      const math::RotationMatrix col_rot(orient.sample(col_t));
      Plot::BranchChainMeta bmeta{};
      auto bind = [&](const Plot::BranchChainMeta &m) { bmeta = m; };
      auto fsh = [&](const math::Vector &, Fragment &f) {
        const float age = f.v1 + bmeta.frame_span_frames;
        const float a = branch_forest_detail::chain_alpha<
            branch_forest_detail::TestForest<W>>(age, bmeta.life_frames,
                                                 bmeta.fade_curve);
        f.color = Color4(Pixel(60000, 45000, 20000), a);
      };
      Plot::BranchForest::draw_frame_time<W, H, 32, false>(
          *forest, ref_pipe, ref_cv, bind, fsh, eval_q8,
          [&](const math::Vector &v) { return col_rot.apply(v); });
      const auto timed_lit = [&](int y) {
        return !is_black(frame1[size_t(y) * W + col]);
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
    HS_EXPECT_LE(mismatched_cols, 4);

    // Growth gate bound: no sample lights a column ahead of birth by
    // more than 1 / (W/2 - dx) frames.
    bool gate_violated = false;
    uint32_t first_birth_q8 = forest->frame_end_q8();
    if (const auto *b0 = forest->first_block()) {
      uint32_t b_arr[64]{};
      forest->decode_run_births(*b0, 0u, b_arr);
      first_birth_q8 = b_arr[0];
    }
    const float first_birth_col_t =
        static_cast<float>(static_cast<int32_t>(first_birth_q8) -
                           static_cast<int32_t>(forest->frame_start_q8())) /
        static_cast<float>(forest->frame_end_q8() - forest->frame_start_q8());
    const float gate_slack = 1.0f / (static_cast<float>(W) * 0.5f - 1.0f);
    for (int col = 0; col < W; ++col) {
      const float col_t = Spacetime::SamplingSurface<W>::time(col);
      if (col_t + gate_slack < first_birth_col_t) {
        for (int y = 0; y < H; ++y) {
          if (!is_black(frame1[size_t(y) * W + col]))
            gate_violated = true;
        }
      }
    }
    HS_EXPECT_FALSE(gate_violated);

    // Verify continuity across next frame boundary.
    forest->advance(1.0f);
    orient.push(math::make_rotation(math::Y_AXIS, 0.50f));
    StubEffect effect2(W, H);
    Canvas canvas2(effect2);
    Plot::BranchForest::draw_column_time<W, H, 128, 32, 4, false>(
        *forest, timed, sink, canvas2, col_shade);
    const std::vector<Pixel> frame2(canvas2.data(), canvas2.data() + W * H);
    const uint64_t energy2 = frame_energy(frame2);
    HS_EXPECT_GT(energy2, energy);
  }

  // Mobius exercises the non-rigid world-stage fallback.
  {
    const math::MobiusGenerator flow{
        {0.3f, 0.2f}, {0.1f, -0.1f}, {-0.1f, 0.2f}};
    math::MobiusParams mp = math::mobius_exp(flow, 0.1f);
    Render::MobiusPlacement placement(mp);
    placement.advance();
    mp = math::mobius_exp(flow, 0.35f);
    placement.advance();

    using AA = Filter::Screen::AntiAlias<W, H>;
    using MobiusPipe = Pipeline<W, H, Filter::World::Mobius, AA>;
    StubEffect effect(W, H);
    Canvas canvas(effect);
    MobiusPipe mobius_pipe{Filter::World::Mobius(placement), AA()};
    Pipeline<W, H, AA> sink{AA()};

    auto col_shade = [&](const Plot::BranchChainAttr &attr, float age_start,
                         float, float time) {
      const float a = branch_forest_detail::chain_alpha<
          branch_forest_detail::TestForest<W>>(
          age_start + time, attr.life_frames, attr.fade_curve(), false);
      return Color4(Pixel(65535, 30000, 45000), a);
    };
    Plot::BranchForest::draw_column_time<W, H, 128, 32, 4, false>(
        *forest, mobius_pipe, sink, canvas, col_shade);
    const std::vector<Pixel> mframe(canvas.data(), canvas.data() + W * H);
    HS_EXPECT_GT(frame_energy(mframe), uint64_t{0});
  }
}

/** @brief Scan::BranchForest: zero double-shading per group, clip cull skips outside groups, stale joins ignored, and dual-stroke transition draws both cleanly. */
inline void test_scan_branch_forest_part_c_invariants() {
  constexpr int W = 96, H = 48;
  const ScopedTemporalSampling sampling(true);
  ScratchScope persist_scope(persistent_arena);
  auto *forest = persistent_arena.make<branch_forest_detail::TestForest<W>>();
  forest->init(persistent_arena, 16.0f);

  auto p = branch_forest_detail::make_test_params(
      Animation::BranchGrowthMode::CONTINUOUS,
      Animation::BranchRootLayout::EQUATOR);
  p.stroke = Animation::BranchStroke::SCAN;
  p.seeds = 2u;
  p.subdivisions = 3u;
  p.fork_depth = 2u;
  p.fade_seconds = 10.0f;
  forest->regrow(p);
  for (int f = 0; f < 10; ++f)
    forest->advance(1.0f);

  const uint32_t pool_before = forest->stats().pool_bytes;

  // 1a) Single isolated Scan group: no pixel is shaded twice.
  {
    auto p1 = branch_forest_detail::make_test_params(
        Animation::BranchGrowthMode::BURST,
        Animation::BranchRootLayout::EQUATOR);
    p1.stroke = Animation::BranchStroke::SCAN;
    p1.seeds = 1u;
    p1.max_depth = 1u;
    p1.branches = 1u;
    p1.max_active_tips = 1u;
    p1.subdivisions = 2u;
    p1.fork_depth = 0u;
    p1.span_arc = 0.28f;
    p1.fade_seconds = 10.0f;
    p1.spawn_rate = 0.0f;
    forest->regrow(p1);
    for (int f = 0; f < 16; ++f)
      forest->advance(1.0f);

    StubEffect effect(W, H);
    Canvas canvas(effect);
    branch_forest_detail::HitRecorder<W, H> rec;
    Scan::BranchScanDrawStats stats{};
    Scan::BranchScanStyle style{2.4f, 0.78f, 1.0f};
    auto color_fn = [](Animation::BranchFadeCurve, float, float, float, float,
                       uint8_t, float) {
      return Color4(Pixel(60000, 40000, 20000), 1.0f);
    };
    Scan::BranchForest::draw<W, H, Scan::BranchForest::DEFAULT_MAX_LINES>(
        *forest, rec, canvas, style, color_fn,
        static_cast<const math::Orientation<1> *>(nullptr), &stats);
    HS_EXPECT_EQ(stats.groups_drawn, 1u);
    int max_hits = 0;
    for (int c : rec.counts)
      max_hits = std::max(max_hits, c);
    HS_EXPECT_LE(max_hits, 1);
  }

  // 1b) Sequential 2-run chain across its turn bisector: no pixel shaded twice.
  {
    auto p2 = branch_forest_detail::make_test_params(
        Animation::BranchGrowthMode::BURST,
        Animation::BranchRootLayout::EQUATOR);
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
    p2.growth_speed = 4.0f;
    p2.fade_seconds = 10.0f;
    p2.spawn_rate = 0.0f;
    forest->set_scan_limits(5u, 2u, 0u);
    forest->regrow(p2);
    for (int f = 0; f < 16; ++f)
      forest->advance(1.0f);

    StubEffect effect(W, H);
    Canvas canvas(effect);
    branch_forest_detail::HitRecorder<W, H> rec;
    Scan::BranchScanDrawStats stats{};
    Scan::BranchScanStyle style{2.2f, 0.85f, 1.0f};
    auto color_fn = [](Animation::BranchFadeCurve, float, float, float, float,
                       uint8_t, float) {
      return Color4(Pixel(60000, 40000, 20000), 1.0f);
    };
    Scan::BranchForest::draw<W, H, Scan::BranchForest::DEFAULT_MAX_LINES>(
        *forest, rec, canvas, style, color_fn,
        static_cast<const math::Orientation<1> *>(nullptr), &stats);
    HS_EXPECT_GE(stats.groups_drawn, 2u);
    int max_hits = 0;
    for (int c : rec.counts)
      max_hits = std::max(max_hits, c);
    HS_EXPECT_LE(max_hits, 1);
    forest->set_scan_limits(Animation::BRANCH_DEFAULT_SCAN_RUN,
                            Animation::BRANCH_DEFAULT_SCAN_JOIN_LIMIT, 0u);
  }

  // 1c) Stale joined relay child dies before parent without corrupting draw.
  {
    auto pr = branch_forest_detail::make_test_params(
        Animation::BranchGrowthMode::RELAY,
        Animation::BranchRootLayout::EQUATOR);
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
    forest->regrow(pr);
    for (int f = 0; f < 45; ++f)
      forest->advance(1.0f);
    StubEffect effect(W, H);
    Canvas canvas(effect);
    Pipeline<W, H> sink{};
    Scan::BranchScanDrawStats stats{};
    Scan::BranchScanStyle style{2.0f, 0.78f, 1.0f};
    auto color_fn = [](Animation::BranchFadeCurve, float, float, float, float,
                       uint8_t, float) {
      return Color4(Pixel(50000, 50000, 50000), 1.0f);
    };
    Scan::BranchForest::draw<W, H, Scan::BranchForest::DEFAULT_MAX_LINES>(
        *forest, sink, canvas, style, color_fn,
        static_cast<const math::Orientation<1> *>(nullptr), &stats);
    HS_EXPECT_GT(stats.groups_drawn, 0u);
    HS_EXPECT_GT(stats.stale_joins_skipped, 0u);
  }

  // Rebuild multi-branch Scan forest for style, clip-cull, and transition checks.
  forest->regrow(p);
  for (int f = 0; f < 10; ++f)
    forest->advance(1.0f);
  const uint32_t pool_after_regrow = forest->stats().pool_bytes;

  // 1d) Group bounds and style change invariance (line_width leaves pool unchanged).
  {
    StubEffect effect(W, H);
    Canvas canvas(effect);
    Pipeline<W, H> sink{};
    Scan::BranchScanDrawStats stats{};
    Scan::BranchScanStyle style{3.6f, 0.78f, 1.0f};
    auto color_fn = [](Animation::BranchFadeCurve, float, float, float, float,
                       uint8_t, float) {
      return Color4(Pixel(60000, 40000, 20000), 1.0f);
    };
    Scan::BranchForest::draw<W, H, Scan::BranchForest::DEFAULT_MAX_LINES>(
        *forest, sink, canvas, style, color_fn,
        static_cast<const math::Orientation<1> *>(nullptr), &stats);
    HS_EXPECT_GT(stats.groups_drawn, 0u);
    HS_EXPECT_LE(stats.max_group_members,
                 static_cast<uint32_t>(Scan::BranchForest::DEFAULT_MAX_LINES));
    HS_EXPECT_EQ(forest->stats().pool_bytes, pool_after_regrow);
    (void)pool_before;
  }

  // 2) Clip region near poles culls equatorial groups without expanding members.
  {
    StubEffect effect(W, H);
    effect.set_clip(0, 3, 0, W);
    Canvas canvas(effect);
    branch_forest_detail::HitRecorder<W, H> rec;
    Scan::BranchScanDrawStats stats{};
    Scan::BranchScanStyle style{2.0f, 0.7f, 1.0f};
    auto color_fn = [](Animation::BranchFadeCurve, float, float, float, float,
                       uint8_t, float) {
      return Color4(Pixel(60000, 40000, 20000), 1.0f);
    };
    Scan::BranchForest::draw<W, H>(
        *forest, rec, canvas, style, color_fn,
        static_cast<const math::Orientation<1> *>(nullptr), &stats);
    HS_EXPECT_EQ(rec.total_plots, 0);
    HS_EXPECT_EQ(stats.expanded_members, 0u);
    HS_EXPECT_GT(stats.groups_culled, 0u);
  }

  // 3) Birth gate + growing-draw separation + dual-stroke transition (SCAN -> PLOT).
  {
    auto p_plot = p;
    p_plot.stroke = Animation::BranchStroke::PLOT;
    p_plot.subdivisions = 0u;
    forest->commit_structural(p_plot);
    forest->advance(1.0f);

    using AA = Filter::Screen::AntiAlias<W, H>;
    StubEffect effect(W, H);
    Canvas canvas(effect);
    Pipeline<W, H, AA> sink{AA()};
    Scan::BranchScanDrawStats stats{};
    Scan::BranchScanStyle style{2.3f, 0.75f, 1.0f};
    auto color_fn = [](Animation::BranchFadeCurve, float, float, float, float,
                       uint8_t, float) {
      return Color4(Pixel(20000, 60000, 30000), 1.0f);
    };
    Scan::BranchForest::draw<W, H>(
        *forest, sink, canvas, style, color_fn,
        static_cast<const math::Orientation<1> *>(nullptr), &stats);
    Plot::BranchForest::draw_column_time<W, H, 128, 32, 4, false>(
        *forest, sink, sink, canvas,
        [&](const Plot::BranchChainAttr &attr, float age_start, float,
            float time) {
          const float age = age_start + time;
          if (age < 0.0f || age >= attr.life_frames)
            return Color4(Pixel(), 0.0f);
          return Color4(Pixel(60000, 20000, 40000), 1.0f);
        });
    const std::vector<Pixel> dual_px(canvas.data(), canvas.data() + W * H);
    HS_EXPECT_GT(frame_energy(dual_px), uint64_t{0});
  }
}

/** @brief Each endpoint dot contributes one anti-aliased splat on either arm. */
inline void test_forward_polyline_vertex_taps_cover_both_arms() {
  constexpr int W = 144;
  constexpr int H = 30;
  const math::MobiusGenerator flow{{0.3f, 0.2f}, {0.1f, -0.1f}, {-0.1f, 0.2f}};
  const math::MobiusParams map = math::mobius_exp(flow, 0.1f);
  Render::MobiusPlacement placement(map);
  placement.reset();

  using AA = Filter::Screen::AntiAlias<W, H>;
  using MobiusPipe = Pipeline<W, H, Filter::World::Mobius, AA>;
  MobiusPipe timed{Filter::World::Mobius(placement), AA()};
  const Pixel color(62000, 32000, 16000);
  constexpr float ALPHA = 0.72f;
  auto shade = [&](size_t head, size_t tail, float, float) {
    return Color4(color, head == tail ? ALPHA : 0.0f);
  };

  for (int arm = 0; arm < 2; ++arm) {
    const float x = 18.4f + static_cast<float>(arm * W / 2);
    const math::Vector end = math::pixel_to_vector<W, H>(x, 14.6f);
    const math::Vector start = math::pixel_to_vector<W, H>(x - 3.0f, 14.6f);
    const math::Vector vertices[] = {start, end};

    std::vector<Pixel> pixels;
    {
      StubEffect ref_effect(W, H);
      Canvas ref(ref_effect);
      const math::Vector mapped = placement.at(0.0f).to_display(end);
      const math::PixelCoords coords = math::vector_to_pixel<W, H>(mapped);
      HS_EXPECT_EQ(static_cast<int>(coords.x) / (W / 2), arm);
      Pipeline<W, H, AA> screen{AA()};
      screen.plot(ref, mapped, color, 0.0f, ALPHA);
      pixels.assign(ref.data(), ref.data() + W * H);
    }
    HS_EXPECT_GT(frame_energy(pixels), uint64_t{0});

    for (size_t size : {size_t{1}, size_t{2}}) {
      StubEffect effect(W, H);
      Canvas canvas(effect);
      Plot::Polyline::draw_forward_polyline_piece<W, H>(
          timed, canvas, std::span(vertices + 2u - size, size), shade, false);
      for (int row = 0; row < H; ++row) {
        for (int col = 0; col < W; ++col)
          HS_EXPECT_TRUE(canvas(col, row) == pixels[size_t(row) * W + col]);
      }
    }
  }
}

} // namespace plot_scan_tests
} // namespace hs_test
