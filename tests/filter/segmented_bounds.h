/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Segmented bounds test cases and fixtures. */

#include "tests/filter/context.h"

namespace hs_test::filter_tests {

// ============================================================================
// Segmented-mode rendering bound
// ============================================================================

/**
 * @brief The base Effect::needs_full_frame() defaults to false.
 */
inline void test_effect_needs_full_frame_default_false() {
  constexpr int W = 8, H = 8;
  hs_test::StubEffect fx(W, H);
  HS_EXPECT_FALSE(fx.needs_full_frame());
}

/**
 * @brief Screen::Trails parity fixture: a fresh trail buffer that plots one
 *        frame's seeds and flushes them onto an effect.
 * @details Fixed seeds sit on every third row and both x halves, plus one
 *          point that sweeps rows across frames. Trail brightness tracks
 *          remaining lifetime.
 */
struct ScreenTrailRig {
  static constexpr int W = 32, ///< Canvas width.
      H = 16,                  ///< Canvas height.
      MAXP = 512;              ///< Trail point capacity.
  /// Trail fade length in frames.
  static constexpr int LIFETIME = 4;
  /// Screen-space trail stage.
  using Trails = Filter::Screen::Trails<MAXP>;

  /** @brief One trail seed. */
  struct Seed {
    int x,   ///< Screen column.
        y;   ///< Screen row.
    Pixel c; ///< Seed color.
  };

  /** @brief Remaining-lifetime trail shade. */
  struct Shade {
    /** @brief Shades a fading trail point.
     * @param t Elapsed fraction of the trail lifetime.
     * @return Opaque gray scaled by remaining lifetime. */
    Color4 operator()(float, float, float t) const {
      const uint16_t v = static_cast<uint16_t>((1.0f - t) * 50000.0f);
      return Color4(Pixel(v, v, v), 1.0f);
    }
  };

  /** @brief Generates trail seeds for one frame.
   * @param f Frame index.
   * @return Fixed seeds and a moving seed. */
  static std::array<Seed, 6> seeds(int f) {
    return {{
        {3, 1, Pixel(10000, 0, 0)},
        {12, 4, Pixel(0, 20000, 0)},
        {20, 7, Pixel(0, 0, 30000)},
        {7, 10, Pixel(15000, 15000, 0)},
        {25, 13, Pixel(0, 25000, 25000)},
        {17, (f * 3) % H, Pixel(40000, 40000, 40000)},
    }};
  }

  /// Shared trail storage.
  alignas(std::max_align_t) static inline uint8_t buf[Trails::STORAGE_BYTES];
  /// Allocator over the shared buffer.
  Arena arena{buf, sizeof(buf)};
  /// Pipeline retaining trails between frames.
  Pipeline<W, H, Trails> pipe{Trails(LIFETIME)};

  /** @brief Binds the trail stage to shared storage. */
  ScreenTrailRig() { pipe.get<Trails>().init_storage(arena); }

  /** @brief Plots the seeds and flushes accumulated trails.
   * @param fx Target effect.
   * @param f Frame index. */
  void frame(hs_test::StubEffect &fx, int f) {
    Canvas c(fx);
    for (const Seed &s : seeds(f))
      pipe.plot(c, s.x, s.y, s.c, 0.0f, 1.0f);
    const Shade shade;
    pipe.flush(c, ScreenTrailRef(shade), 1.0f);
  }
};

/**
 * @brief Unculled trail seeds re-emit identically under a fixed clip.
 */
inline void test_screen_trails_banded_matches_full() {
  constexpr int W = ScreenTrailRig::W, H = ScreenTrailRig::H;
  constexpr int K = 4; // frames driven
  constexpr int MID = H / 2;

  // Effect instances alias the same static double buffer (single-live guard),
  // so each run is scoped closed before the next.
  auto run = [&](int cy0, int cy1) {
    ScreenTrailRig rig;
    hs_test::StubEffect fx(W, H);
    fx.set_clip(cy0, cy1, 0, W);
    for (int f = 0; f < K; ++f) {
      rig.frame(fx, f);
      fx.advance_display();
    }
    std::vector<Pixel> frame;
    capture_frame<W, H>(fx, frame);
    return frame;
  };

  const auto full = run(0, H);
  const auto top = run(0, MID);
  const auto bottom = run(MID, H);
  for (size_t i = 0; i < full.size(); ++i)
    HS_EXPECT_EQ((i < MID * W ? top : bottom)[i], full[i]);
  HS_EXPECT_GT(frame_energy(full), 0u);
}

/**
 * @brief Unculled trail seeds re-emit identically under a moving clip.
 * @details The clip alternates between [0, W/2) and [W/2, W) on successive
 *          frames; each frame's written half must equal that half of a
 *          full-canvas instance, so a point seeded while its half was clipped
 *          away must still re-emit once the clip swings back.
 */
inline void test_screen_trails_alternating_clip_matches_full() {
  constexpr int W = ScreenTrailRig::W, H = ScreenTrailRig::H;
  constexpr int K = 6; // frames driven
  constexpr int MID = W / 2;

  // flip alternates the x clip per frame; the reference run leaves the effect
  // at full canvas. Effect instances alias the same static double buffer, so
  // each run is scoped closed before the next.
  auto run = [&](bool flip) {
    ScreenTrailRig rig;
    hs_test::StubEffect fx(W, H);
    std::array<std::vector<Pixel>, K> frames;
    for (int f = 0; f < K; ++f) {
      // Ahead of the Canvas: its stale-pixel clear honours the clip set here.
      if (flip)
        fx.set_clip(0, H, (f % 2) ? MID : 0, (f % 2) ? W : MID);
      rig.frame(fx, f);
      fx.advance_display();
      capture_frame<W, H>(fx, frames[f]);
    }
    return frames;
  };

  const auto full = run(false);
  const auto flipped = run(true);
  int lit = 0;
  for (int f = 0; f < K; ++f) {
    const int x0 = (f % 2) ? MID : 0;
    const int x1 = (f % 2) ? W : MID;
    for (int y = 0; y < H; ++y) {
      for (int x = x0; x < x1; ++x) {
        const int i = y * W + x;
        HS_EXPECT_EQ(flipped[f][i], full[f][i]);
        lit += full[f][i] != Pixel{};
      }
    }
  }
  HS_EXPECT_GT(lit, 0);
}

/**
 * @brief Proves a band-clipped feedback effect DIVERGES from the full-frame
 *        render.
 * @details Feedback reads the previous frame (`cv.prev_data()`) at unbounded
 *          warp offsets. A melt warp drips
 *          content south across the segment boundary from rows a worker clipped
 *          to the bottom band never seeded.
 */
inline void test_feedback_banded_diverges_from_full() {
  constexpr int W = 64, H = 64; // divisible by the downsample (4)
  using FB = Filter::Pixel::Feedback<W, H>;
  constexpr int K = 3;
  constexpr int MID = H / 2;

  auto run = [&](int cy0, int cy1) {
    // melt_warp with noise disabled drips deterministically south.
    ::Feedback::Style style{};
    style.space_fn = &::Feedback::melt_warp;
    style.noise = nullptr;
    style.speed = 6.0f;
    style.fade = 0.9f;
    style.downsample = 4;
    Pipeline<W, H, FB> pipe{FB(style)};

    hs_test::StubEffect fx(W, H);
    fx.set_clip(cy0, cy1, 0, W);

    // Frame 0: seed a bright band straddling the boundary, THROUGH the clipped
    // pipeline, so a band-clipped worker only seeds rows inside its band.
    {
      Canvas c(fx);
      auto &frame = pipe.begin_frame(c, 1.0f);
      for (int y = MID - 4; y < MID + 4; ++y)
        for (int x = 0; x < W; ++x)
          frame.plot(c, x, y, Pixel(40000, 40000, 40000), 0.0f, 1.0f);
    }
    fx.advance_display();

    for (int f = 0; f < K; ++f) {
      {
        Canvas c(fx);
        (void)pipe.begin_frame(c, 1.0f);
      }
      fx.advance_display();
    }
    std::vector<Pixel> frame;
    capture_frame<W, H>(fx, frame);
    return frame;
  };

  const auto full = run(0, H);
  const auto bottom = run(MID, H);
  int mismatches = 0;
  int full_bottom_lit = 0;
  for (size_t i = MID * W; i < full.size(); ++i) {
    mismatches += full[i] != bottom[i];
    full_bottom_lit += full[i] != Pixel{};
  }
  HS_EXPECT_GT(mismatches, 0);
  HS_EXPECT_GT(full_bottom_lit, 0);
}

} // namespace hs_test::filter_tests
