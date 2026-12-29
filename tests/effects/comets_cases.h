/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Comets white-box cases. */
#pragma once

#include "effects/Comets.h"
#include "tests/effects/fixture.h"

namespace hs_test::effects_tests {

/**
 * @brief White-box accessor for Comets paths, palette wipes and trail rendering.
 */
struct CometsWhiteBox {
  using FullComets = Comets<DEFAULT_W, DEFAULT_H>;

  /** @brief Parameter validation rejects paths whose closing domain overflows. */
  static void test_rejects_unclosable_path() {
    auto params = FullComets::initial_params();
    HS_EXPECT_TRUE(FullComets::valid_params(params));
    params.function.m2 = 1.2e-38f;
    params.function.domain = 1.0f;
    HS_EXPECT_FALSE(FullComets::valid_params(params));
  }

  /**
   * @brief Verifies every authored function table entry closes its loop.
   * @details The snapped endpoint must coincide with the t=0 start (0,1,0),
   *          and the snap must stay positive.
   */
  static void test_paths_close() {
    int idx = 0;
    for (const PresetEntry<math::LissajousParams> &entry :
         FullComets::PRESETS) {
      const math::LissajousParams &cfg = entry.params;
      const float cd = FullComets::closing_domain(cfg);
      HS_EXPECT_GT(cd, 0.0f); // floor-at-1 keeps the head moving
      // m2*domain >= PI keeps the floor from rewriting an authored domain.
      HS_EXPECT_GE(cfg.m2 * cfg.domain, math::PI_F);
      const math::Vector start = math::lissajous(cfg.m1, cfg.m2, cfg.a, 0.0f);
      const math::Vector end = math::lissajous(cfg.m1, cfg.m2, cfg.a, cd);
      const float gap = (end - start).magnitude();
      if (gap > 1e-3f)
        std::printf("  COMETS entry %d does not close: gap=%.6f\n", idx,
                    static_cast<double>(gap));
      HS_EXPECT_LT(gap, 1e-3f);
      ++idx;
    }
  }

  using C = Comets<SMALL_W, SMALL_H>;
  static constexpr int wipe_frames() { return C::WIPE_FRAMES; }
  static constexpr int palette_period_frames() {
    return C::PALETTE_PERIOD_FRAMES;
  }
  static void roll_palette_over(C &c) { c.update_palette(); }
  static int wipe_frames_remaining(const C &c) {
    return c.wipe.frames_remaining;
  }
  static const GenerativePalette::Snapshot &palette_start(const C &c) {
    return c.wipe.start;
  }
  static const GenerativePalette::Snapshot &palette_target(const C &c) {
    return c.wipe.target;
  }
  static const math::Quaternion &node_orientation(const C &c) {
    return c.node->orientation.get();
  }
  static size_t trail_length(const C &c) { return c.node->trail.length(); }
  static int dwell_frames() { return C::PRESET_DWELL_FRAMES; }

  /**
   * @brief A disc recorded this frame leaves dark the columns swept before
   *        its sub-pose was reached.
   */
  static void test_births_skip_earlier_columns() {
    constexpr int W = 288, H = 144;
    using F = Comets<W, H>;
    reset_globals();
    pin_frame_clock(0);
    F fx;
    fx.init();
    fx.params.cycle_duration = F::CYCLE_DURATION_MIN;
    constexpr float PIXEL = math::TWO_PI_F / W;
    int checked = 0;
    for (int f = 0; f < 48; ++f) {
      draw_pinned_frame(fx, f);
      const auto &trail = fx.node->trail;
      const auto &newest = trail.get(trail.length() - 1);
      const int last = newest.length() - 1;
      const float reach = fx.params.thickness + 3.0f * PIXEL;
      const auto centre = [&](const math::Quaternion &q) {
        return fx.orientation.orient(math::rotate(fx.node->v, q));
      };
      for (int j = 1; j < last; ++j) {
        const math::Vector c = centre(newest.get(j));
        const math::PixelCoords px = math::vector_to_pixel<W, H>(c);
        const int x = static_cast<int>(lroundf(px.x)) % W;
        const int y = static_cast<int>(lroundf(px.y));
        const float fraction = Spacetime::SamplingSurface<W>::time(x);
        if (y < 0 || y >= H ||
            fraction >= static_cast<float>(j) / last - 2.0f / (W / 2))
          continue;
        bool clear = true;
        for (size_t i = 0; i < trail.length() && clear; ++i) {
          const auto &record = trail.get(i);
          for (int k = 0; k < record.length() && clear; ++k) {
            const bool same_record = i + 1 == trail.length();
            if (same_record && static_cast<float>(k) / last > fraction)
              continue;
            const float angle = math::fast_acos(
                hs::clamp(math::dot(centre(record.get(k)), c), -1.0f, 1.0f));
            clear = angle > reach;
          }
        }
        if (!clear)
          continue;
        ++checked;
        HS_EXPECT_TRUE(is_black(fx.get_pixel(x, y)));
      }
    }
    HS_EXPECT_GT(checked, 0);
  }

  static const BakedPalette &baked_palette(const C &c) {
    return c.baked_palette.view();
  }
  static const BakedPalette &drawn_palette(const C &c) {
    return c.drawn_palette.view();
  }
  static bool wipe_pending(const C &c) { return c.wipe.pending; }

  /** @brief Compares a sweep with each disc's colors in consecutive histories.
   * @param records Number of frames before the measured sweep.
   * @param wipe Whether the palette changes during the sweep. */
  static void check_trail_colors(int records, bool wipe) {
    HS_CONTEXT("prior records", records);
    HS_CONTEXT("wipe", wipe);
    reset_globals();
    C fx;
    fx.init();
    hs_test::run_frames(fx, records - 2);
    if (wipe)
      roll_palette_over(fx);
    hs_test::run_frames(fx, 2);

    auto &trail = fx.node->trail;
    const auto shade = [&](float t) {
      Color4 color = fx.baked_palette.get(t);
      color.alpha *= math::quintic_kernel(t) * fx.params.alpha;
      return color;
    };
    std::vector<Color4> previous;
    deep_tween(trail, [&](const math::Quaternion &, float t) {
      previous.push_back(shade(t));
    });
    // The last sub-pose of an evicted record starts its successor.
    const size_t first =
        records == C::TRAIL_LENGTH ? trail.get(0).length() - 1 : 0;
    hs_test::run_frames(fx, 1);
    if (wipe)
      HS_EXPECT_FALSE(drawn_palette(fx).same_entries(baked_palette(fx)));
    std::vector<Pixel> actual;
    capture_frame<SMALL_W, SMALL_H>(fx, actual);

    const auto expected = column_time_oracle<SMALL_W, SMALL_H>([&](float u) {
      return draw_captured<SMALL_W, SMALL_H>(fx, [&](Canvas &canvas) {
        ScratchScope scope(scratch_arena_a);
        auto basis = Scan::prepare_column_basis<SMALL_W, SMALL_H>(
            scratch_arena_a, fx.orientation);
        Scan::ColumnBasisScope column_scope(canvas, basis);
        size_t i = first;
        deep_tween(trail, [&](size_t record, size_t sub,
                              const math::Quaternion &q, float t) {
          const Color4 start =
              i < previous.size() ? previous[i++] : previous.back();
          if (record + 1 == trail.length() &&
              u < float(sub) / (trail.get(record).length() - 1))
            return;
          const Color4 color = start.lerp(shade(t), u);
          auto shader = [&](const math::Vector &, Fragment &f) {
            f.color = color;
          };
          const auto center =
              fx.orientation.orient(math::rotate(fx.node->v, q));
          Scan::Point::draw<SMALL_W, SMALL_H>(fx.filters, canvas, center,
                                              fx.params.thickness, shader);
        });
      });
    });
    HS_EXPECT_GT(expect_frames_within("comets trail", actual, expected, 2), 30);
  }
};

/** @brief Trail age and palette changes follow the sweep on both arms. */
inline void test_comets_trail_shades_at_column_time() {
  using WB = CometsWhiteBox;
  WB::check_trail_colors(24, true);
  WB::check_trail_colors(WB::C::TRAIL_LENGTH - 1, false);
  WB::check_trail_colors(WB::C::TRAIL_LENGTH, false);
}

/**
 * @brief During a wipe the drawn LUT is the one the previous frame scanned;
 *        the arming frame holds the palette.
 */
inline void test_comets_wipe_history() {
  using WB = CometsWhiteBox;
  reset_globals();
  WB::C effect;
  effect.init();
  hs_test::run_frames(effect, 4);
  WB::roll_palette_over(effect);
  HS_EXPECT_TRUE(WB::wipe_pending(effect));
  ScratchScope scope(scratch_arena_b);
  BakedPaletteStorage before;
  before.clone_from(WB::baked_palette(effect), scratch_arena_b);
  hs_test::run_frames(effect, 1);
  HS_EXPECT_TRUE(WB::baked_palette(effect).same_entries(before.view()));
  for (int f = 0; f < 3; ++f) {
    before.rebake_copy(WB::baked_palette(effect));
    hs_test::run_frames(effect, 1);
    HS_EXPECT_TRUE(WB::drawn_palette(effect).same_entries(before.view()));
    HS_EXPECT_FALSE(WB::baked_palette(effect).same_entries(before.view()));
  }
}

/**
 * @brief Field-wise equality for two generative-palette snapshots.
 * @param a First snapshot.
 * @param b Second snapshot.
 * @return true when every authored key and axis range matches.
 */
inline bool palette_snapshots_equal(const GenerativePalette::Snapshot &a,
                                    const GenerativePalette::Snapshot &b) {
  if (a.key_count != b.key_count || a.lightness_low != b.lightness_low ||
      a.lightness_high != b.lightness_high || a.chroma_low != b.chroma_low ||
      a.chroma_high != b.chroma_high ||
      a.lightness_curve != b.lightness_curve ||
      a.chroma_curve != b.chroma_curve)
    return false;
  for (size_t i = 0; i < a.keys.size(); ++i)
    if (a.keys[i].bytes != b.keys[i].bytes)
      return false;
  return true;
}

/**
 * @brief Pins Comets' mid-wipe rollover skip.
 * @details A rollover while a ColorWipe is animating is dropped, since the
 *          live ColorWipe holds references to wipe.start/wipe.target. A
 *          rollover arms again once the wipe drains.
 */
inline void test_comets_rollover_skipped_mid_wipe() {
  using WB = CometsWhiteBox;
  reset_globals();

  WB::C effect;
  effect.init();

  WB::roll_palette_over(effect);
  HS_EXPECT_EQ(WB::wipe_frames_remaining(effect), WB::wipe_frames());
  const GenerativePalette::Snapshot start = WB::palette_start(effect);
  const GenerativePalette::Snapshot target = WB::palette_target(effect);

  WB::roll_palette_over(effect);
  HS_EXPECT_EQ(WB::wipe_frames_remaining(effect), WB::wipe_frames());
  HS_EXPECT_TRUE(palette_snapshots_equal(start, WB::palette_start(effect)));
  HS_EXPECT_TRUE(palette_snapshots_equal(target, WB::palette_target(effect)));

  // `PaletteWipe::step` skips the arming frame.
  hs_test::run_frames(effect, WB::wipe_frames() + 1);
  HS_EXPECT_EQ(WB::wipe_frames_remaining(effect), 0);

  WB::roll_palette_over(effect);
  HS_EXPECT_EQ(WB::wipe_frames_remaining(effect), WB::wipe_frames());
}

/** @brief Manual Comets selection restarts the authored path deterministically. */
inline void test_comets_manual_preset_restarts_path() {
  using WB = CometsWhiteBox;
  reset_globals();

  WB::C effect;
  effect.init();
  hs_test::run_frames(effect, 7);

  HS_EXPECT_EQ(effect.updateParameter("Cycle Dur", 19.75f),
               ParamSetResult::APPLIED);
  HS_REQUIRED_PARAM(cycle, effect, "Cycle Dur");
  HS_EXPECT_EQ(cycle->get(), 20.0f);
  constexpr size_t PRESET = 0;
  HS_EXPECT_TRUE(effect.selectPreset(PRESET));
  HS_EXPECT_EQ(WB::node_orientation(effect), math::Quaternion());
  HS_EXPECT_EQ(WB::trail_length(effect), 0u);

  hs_test::run_frames(effect, 1);
  const math::Quaternion first_step = WB::node_orientation(effect);
  HS_EXPECT_EQ(WB::trail_length(effect), 1u);

  hs_test::run_frames(effect, 7);
  HS_EXPECT_TRUE(effect.selectPreset(PRESET));
  HS_EXPECT_EQ(WB::node_orientation(effect), math::Quaternion());
  HS_EXPECT_EQ(WB::trail_length(effect), 0u);

  hs_test::run_frames(effect, 1);
  HS_EXPECT_EQ(WB::node_orientation(effect), first_step);

  // Manual selection pauses the automatic dwell countdown as well as
  // selecting the requested path.
  hs_test::run_frames(effect, WB::dwell_frames());
  HS_EXPECT_EQ(effect.getPresetIndex(), PRESET);
}

/** @brief Pausing preset advancement leaves the periodic palette wipe running. */
inline void test_comets_palette_rolls_while_presets_paused() {
  using WB = CometsWhiteBox;
  reset_globals();
  WB::C effect;
  effect.init();
  constexpr size_t PRESET = 4;
  HS_EXPECT_TRUE(effect.selectPreset(PRESET));
  ScratchScope scope(scratch_arena_b);
  BakedPaletteStorage initial;
  initial.clone_from(WB::baked_palette(effect), scratch_arena_b);
  hs_test::run_frames(
      effect, std::max<int>(WB::dwell_frames(), WB::palette_period_frames()) +
                  WB::wipe_frames() + 2);
  HS_EXPECT_EQ(effect.getPresetIndex(), PRESET);
  HS_EXPECT_FALSE(WB::baked_palette(effect).same_entries(initial.view()));
}

} // namespace hs_test::effects_tests
