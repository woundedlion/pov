/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Dynamo white-box cases. */
#pragma once

#include "effects/Dynamo.h"
#include "tests/effects/fixture.h"

namespace hs_test::effects_tests {

/**
 * @brief White-box accessor for Dynamo's leader drag, palette wipes and trail
 * ring.
 */
struct DynamoWhiteBox {
  /** @brief Lowering the gap closes slack toward the nearest leader column. */
  static void test_gap_reduction_uses_shortest_path() {
    reset_globals();
    Dynamo<DEFAULT_W, DEFAULT_H> effect;
    effect.init();
    HS_EXPECT_EQ(effect.updateParameter("Gap", 1.75f), ParamSetResult::APPLIED);
    HS_EXPECT_EQ(effect.params.gap, 2);
    for (int direction : {-1, 1}) {
      typename Dynamo<DEFAULT_W, DEFAULT_H>::Node leader, follower;
      leader.x = 0;
      leader.v = direction;
      follower.x = math::wrap(direction * 6, DEFAULT_W);
      follower.v = direction;
      effect.drag(leader, follower);
      HS_EXPECT_EQ(follower.x, math::wrap(direction * 2, DEFAULT_W));
      HS_EXPECT_EQ(follower.v, -direction);
    }
  }

  /**
   * @brief Verifies color() is memory-safe and in-range under inverted bands.
   * @details Stages inverted overlapping-wipe boundaries and pins finite alpha
   * in [0,1] across the angular span. Palette indexing is bounded by the boundary
   * container's capacity.
   */
  static void test_overlapping_wipes_stay_in_range() {
    // init() bakes from persistent_arena and schedules on the global timeline.
    reset_globals();

    Dynamo<DEFAULT_W, DEFAULT_H> effect;
    effect.init();

    HS_EXPECT_EQ(effect.updateParameter("Wipe Dur", 20.75f),
                 ParamSetResult::APPLIED);
    HS_EXPECT_EQ(effect.params.wipe_duration, 21);
    const Color4 opening = effect.color(math::Z_AXIS, 0.5f);
    effect.color_wipe();
    HS_EXPECT_EQ(effect.color(math::Z_AXIS, 0.5f).color, opening.color);
    effect.palette_boundaries.front() = math::PI_F + effect.WIPE_BLEND_WIDTH;
    effect.prepare_wipe_boundaries();
    HS_EXPECT_EQ(effect.color(math::Z_AXIS * -1.0f, 0.5f).color,
                 effect.baked_palettes[0].get(0.5f).color);
    effect.color_wipe();
    HS_EXPECT_SIZE_OR_RETURN(effect.palette_boundaries, 2);

    // The newer band (index 0) overtakes the older (index 1): non-monotonic
    // order. These magnitudes also reach the second boundary and the
    // baked_palettes[i+1] access for part of the sweep.
    effect.palette_boundaries[0] = 1.5f; // newer, overtaken ahead of the older
    effect.palette_boundaries[1] = 0.5f; // older, left behind
    effect.prepare_wipe_boundaries();

    // PALETTE_NORMAL is Z_AXIS, so v = (sin theta, 0, cos theta) sweeps
    // angle_between(v, normal) across the full [0, PI] band span.
    constexpr int STEPS = 256;
    for (int i = 0; i <= STEPS; ++i) {
      float theta =
          math::PI_F * static_cast<float>(i) / static_cast<float>(STEPS);
      math::Vector v(std::sin(theta), 0.0f, std::cos(theta));
      Color4 c = effect.color(v, 0.5f);
      HS_EXPECT_TRUE(std::isfinite(c.alpha));
      HS_EXPECT_GE(c.alpha, 0.0f);
      HS_EXPECT_LE(c.alpha, 1.0f);
    }

    effect.palette_boundaries[0] = effect.WIPE_COMPLETE;
    effect.prepare_wipe_boundaries();
    const Color4 newest = effect.baked_palettes[0].get(0.5f);
    const Color4 covered = effect.color(math::Z_AXIS * -1.0f, 0.5f);
    HS_EXPECT_EQ(covered.color, newest.color);
    HS_EXPECT_EQ(covered.alpha, newest.alpha);
  }

  /** @brief Pins disjoint band colors and overlapping wipe continuity. */
  static void test_wipe_band_colors() {
    reset_globals();

    Dynamo<DEFAULT_W, DEFAULT_H> effect;
    effect.init();
    effect.color_wipe();
    effect.color_wipe();
    HS_EXPECT_SIZE_OR_RETURN(effect.palette_boundaries, 2);

    const auto direction = [](float theta) {
      return math::Vector(std::sin(theta), 0.0f, std::cos(theta));
    };
    const auto angle = [&](float theta) {
      return math::fast_acos(hs::clamp(
          math::dot(direction(theta), effect.PALETTE_NORMAL), -1.0f, 1.0f));
    };
    constexpr float FIRST = 0.9f, SECOND = 2.6f;
    effect.palette_boundaries[0] = angle(FIRST);
    effect.palette_boundaries[1] = angle(SECOND);
    effect.prepare_wipe_boundaries();
    HS_EXPECT_LT(effect.palette_boundaries[0] + effect.WIPE_BLEND_WIDTH,
                 effect.palette_boundaries[1] - effect.WIPE_BLEND_WIDTH);

    constexpr float T = 0.5f;
    Pixel bands[3];
    for (int i = 0; i < 3; ++i)
      bands[i] = effect.baked_palettes[i].get(T).color;
    HS_EXPECT_NE(bands[0], bands[1]);
    HS_EXPECT_NE(bands[1], bands[2]);

    HS_EXPECT_EQ(effect.color(math::Z_AXIS, T).color, bands[0]);
    HS_EXPECT_EQ(effect.color(direction(1.75f), T).color, bands[1]);
    const float BOUNDARIES[2] = {FIRST, SECOND};
    for (int i = 0; i < 2; ++i) {
      const Pixel mid = effect.color(direction(BOUNDARIES[i]), T).color;
      const Pixel expected =
          bands[i].lerp16(bands[i + 1], float_to_pixel16(0.5f));
      HS_EXPECT_LE(max_channel_gap(mid, expected), 1);
    }

    effect.baked_palettes[0].rebake(
        SolidColorPalette(Color4(Pixel(65535, 0, 0), 1.0f)));
    effect.baked_palettes[1].rebake(
        SolidColorPalette(Color4(Pixel(0, 65535, 0), 0.6f)));
    effect.baked_palettes[2].rebake(
        SolidColorPalette(Color4(Pixel(0, 0, 65535), 0.25f)));
    effect.palette_boundaries[0] = 1.0f;
    effect.palette_boundaries[1] = 1.5f;
    effect.prepare_wipe_boundaries();
    const float edge = effect.palette_boundaries[0] + effect.WIPE_BLEND_WIDTH;
    const auto before = effect.color(direction(edge - 0.001f), T);
    const auto after = effect.color(direction(edge + 0.001f), T);
    HS_EXPECT_LE(max_channel_gap(before.color, after.color), 128);
    HS_EXPECT_LE(fabsf(before.alpha - after.alpha), 0.005f);
  }

  using D = Dynamo<DEFAULT_W, DEFAULT_H>;
  using Ring = Filter::World::Trails<D::TRAIL_CAPACITY>;
  static constexpr int trail_capacity() { return D::TRAIL_CAPACITY; }
  static constexpr int trail_len_max() { return D::TRAIL_LEN_MAX; }
  static constexpr float speed_max() { return D::SPEED_MAX; }
  static void set_speed(D &d, float v) { d.params.speed = v; }
  static void set_trail_length(D &d, int v) { d.params.trail_length = v; }
  static float trail_ceiling(const D &d) { return d.params.trail_ceiling; }
  static uint32_t emitted_points(const D &d) { return d.emitted_points; }
  static uint32_t points_per_emission(const D &d) {
    return d.points_per_emission;
  }
  static size_t trail_points(D &d) { return d.filters.get<Ring>().size(); }

  /** @brief A long trail shrinks immediately and regains one frame per recovery interval. */
  static void test_trail_cap_recovery() {
    reset_globals();
    Dynamo<SMALL_W, SMALL_H> effect;
    effect.init();
    effect.params.speed = 0;
    effect.params.trail_length = effect.TRAIL_LEN_MAX;
    effect.points_per_emission = effect.TRAIL_CAPACITY / 40;
    for (int frame = 0; frame <= 2 * effect.TRAIL_RECOVERY_FRAMES; ++frame) {
      HS_CONTEXT("frame", frame);
      effect.draw_frame();
      effect.advance_display();
      HS_EXPECT_EQ(effect.params.trail_ceiling,
                   40.0f + frame / effect.TRAIL_RECOVERY_FRAMES);
    }
  }

  /** @brief A one-frame trail lights the live strand, its replay and whole
   *         frames on the shipped palette. */
  static void test_single_frame_trail_is_lit() {
    constexpr int W = SMALL_W, H = SMALL_H;
    for (const bool timed : {false, true}) {
      HS_CONTEXT("timed", timed);
      reset_globals();
      const ScopedTemporalSampling sampling(timed);
      HS_EXPECT_EQ(Spacetime::flat_surface(), !timed);
      Dynamo<W, H> effect;
      effect.init();
      {
        Canvas canvas(effect);
        ScratchScope pose_storage(scratch_arena_b);
        typename Dynamo<W, H>::CopyPoses poses;
        effect.prepare_copy_poses(poses);
        effect.template draw_nodes<true>(canvas, 0.0f, poses);
      }
      effect.advance_display();
      HS_EXPECT_GT((count_lit_region<W, H>(effect)), size_t{0});
      {
        Canvas canvas(effect);
        effect.template flush_trail<true>(canvas);
      }
      effect.advance_display();
      HS_EXPECT_GT((count_lit_region<W, H>(effect)), size_t{0});

      for (const bool capped : {false, true}) {
        HS_CONTEXT("capped", capped);
        effect.params.trail_length = capped ? effect.TRAIL_LEN_MAX : 1;
        for (int frame = 0; frame < 3; ++frame) {
          if (capped)
            effect.points_per_emission = effect.TRAIL_CAPACITY;
          effect.draw_frame();
          effect.advance_display();
          if (capped)
            HS_EXPECT_EQ(effect.params.trail_ceiling, 1.0f);
          HS_EXPECT_GT((count_lit_region<W, H>(effect)), size_t{0});
        }
      }
    }
  }
};

/** @brief Live samples and accepted seeds fit before each steady-load flush. */
inline void check_dynamo_steady_load() {
  using WB = DynamoWhiteBox;
  reset_globals();
  WB::D effect;
  effect.init();
  WB::set_speed(effect, 3.0f);
  WB::set_trail_length(effect, WB::trail_len_max());

  constexpr size_t CAPACITY = WB::trail_capacity();
  size_t seeds = 0;
  for (int frame = 0; frame < WB::trail_len_max() - 1; ++frame) {
    const size_t live = WB::trail_points(effect);
    effect.draw_frame();
    HS_EXPECT_GE(WB::trail_ceiling(effect), 2.0f);
    HS_EXPECT_LE(live + WB::emitted_points(effect), CAPACITY);
    seeds += WB::emitted_points(effect);
    effect.advance_display();
  }
  HS_EXPECT_GT(seeds, CAPACITY);
}

/**
 * @brief Pins Dynamo's trail-ring ceiling as the thing that keeps the ring from
 *        evicting.
 * @details Past trail_length_ceiling() the ring would evict points of
 *          arbitrary age. At both sliders' maxima the requested trail would
 *          overrun while steady-state occupancy stays inside the ring.
 */
inline void test_dynamo_trail_ceiling_bounds_the_ring() {
  check_dynamo_steady_load();
  using WB = DynamoWhiteBox;
  reset_globals();

  WB::D effect;
  effect.init();

  constexpr float MAX_SPEED = WB::speed_max();
  constexpr int MAX_TRAIL = WB::trail_len_max();
  WB::set_speed(effect, MAX_SPEED);
  WB::set_trail_length(effect, MAX_TRAIL);

  const auto capacity = static_cast<uint32_t>(WB::trail_capacity());
  for (int f = 0; f < MAX_TRAIL + 2; ++f) {
    effect.draw_frame();
    effect.advance_display();
    HS_EXPECT_LT(WB::trail_points(effect), static_cast<size_t>(capacity));
  }

  // Points buffered per frame at this speed: points_per_emission per whole step,
  // and speed_accumulator carries at most one extra step into a frame.
  const uint32_t per_frame =
      WB::points_per_emission(effect) * (static_cast<uint32_t>(MAX_SPEED) + 1);
  HS_EXPECT_GT(per_frame, 0u);
  HS_EXPECT_GT(per_frame * static_cast<uint32_t>(MAX_TRAIL), capacity);
  HS_EXPECT_GT(WB::trail_points(effect), size_t{0});
  HS_EXPECT_LT(WB::trail_points(effect), static_cast<size_t>(capacity));
}

/**
 * @brief Ring growth equals the frame's summed trail-records delta when nothing ages out.
 */
inline void test_dynamo_emitted_points_counts_ring_seeds() {
  using WB = DynamoWhiteBox;
  reset_globals();

  WB::D effect;
  effect.init();
  WB::set_trail_length(effect, 100);
  WB::set_speed(effect, 1.0f);
  constexpr int FRAMES = 3;

  for (int f = 0; f < FRAMES; ++f) {
    const size_t before = WB::trail_points(effect);
    effect.draw_frame();
    effect.advance_display();
    HS_EXPECT_GT(WB::trail_ceiling(effect), static_cast<float>(FRAMES));
    const size_t seeded = WB::trail_points(effect) - before;
    HS_EXPECT_GT(WB::emitted_points(effect), 0u);
    HS_EXPECT_EQ(seeded, static_cast<size_t>(WB::emitted_points(effect)));
  }
}

} // namespace hs_test::effects_tests
