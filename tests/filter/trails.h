/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Trail quantization, capacity replacement and ttl lifecycle.
 */

#include "tests/filter/context.h"

namespace hs_test::filter_tests {

// ============================================================================
// World/Screen::Trails: quantization, capacity replacement and ttl lifecycle
// ============================================================================

/**
 * @brief Verifies plot() passes the frame through and stores it, and flush()
 *        decodes the int16 entry and re-emits it (then ages) within the
 *        rounded snorm16 component error bound.
 */
inline void test_world_trails_int16_quantization_roundtrip() {
  constexpr int CAP = 8;
  alignas(std::max_align_t) static uint8_t
      buf[Filter::World::Trails<CAP>::STORAGE_BYTES];
  Arena arena(buf, sizeof(buf));
  Filter::World::Trails<CAP> trails(/*lifetime=*/10);
  trails.init_storage(arena);

  const math::Vector v0 = math::Vector(0.3f, -0.6f, 0.74f).normalized();

  // plot() passes the frame through and (age=0 -> ttl=10>0) stores it.
  int passthru = 0;
  trails.plot(
      v0, Pixel(100, 100, 100), 0.0f, 1.0f,
      [&](const math::Vector &, const Pixel &, float, float) { ++passthru; });
  HS_EXPECT_EQ(passthru, 1);
  HS_EXPECT_EQ(trails.size(), (size_t)1);
  trails.plot(
      v0, Pixel(100, 100, 100), 0x1p31f, 1.0f,
      [&](const math::Vector &, const Pixel &, float, float) { ++passthru; });
  HS_EXPECT_EQ(passthru, 2);
  HS_EXPECT_EQ(trails.size(), (size_t)1);
  HS_EXPECT_EQ(trails.records(), 2u);

  // flush() decodes the int16 entry and re-emits it, then ages (10->9, alive).
  math::Vector decoded(0, 0, 0);
  int emitted = 0;
  auto trail = [](const math::Vector &, float) {
    return Color4(Pixel(60000, 60000, 60000), 1.0f);
  };
  trails.flush(WorldTrailRef(trail), 1.0f,
               [&](const math::Vector &v, const Pixel &, float, float) {
                 decoded = v;
                 ++emitted;
               });
  HS_EXPECT_EQ(emitted, 1);
  HS_EXPECT_VEC(decoded, v0, SNORM3_COMPONENT_BOUND);
}

/**
 * @brief Verifies a component pushed past the unit cube saturates rather than
 *        overflowing int16 and wrapping to a garbage point on the far side of
 *        the sphere.
 * @details encode() clamps to [-1, 1] before quantizing.
 */
inline void test_world_trails_clamps_out_of_range() {
  constexpr int CAP = 4;
  alignas(std::max_align_t) static uint8_t
      buf[Filter::World::Trails<CAP>::STORAGE_BYTES];
  Arena arena(buf, sizeof(buf));
  Filter::World::Trails<CAP> trails(/*lifetime=*/10);
  trails.init_storage(arena);

  // 1.8*32767 and -1.5*32767 overflow int16; both must saturate to +/-1.
  const math::Vector V = math::Vector(1.8f, 0.5f, -1.5f);
  trails.plot(V, Pixel(1, 1, 1), 0.0f, 1.0f,
              [](const math::Vector &, const Pixel &, float, float) {});

  math::Vector decoded(0, 0, 0);
  auto trail = [](const math::Vector &, float) {
    return Color4(Pixel(60000, 60000, 60000), 1.0f);
  };
  trails.flush(
      WorldTrailRef(trail), 1.0f,
      [&](const math::Vector &d, const Pixel &, float, float) { decoded = d; });
  HS_EXPECT_NEAR(decoded.x, 1.0f, 1e-3f);  // saturated, not wrapped negative
  HS_EXPECT_NEAR(decoded.y, 0.5f, 1e-3f);  // in range: untouched
  HS_EXPECT_NEAR(decoded.z, -1.0f, 1e-3f); // saturated
}

/** @brief Capacity eviction retains a bounded live set and accepts new points. */
inline void test_world_trails_capacity_evicts_one_slot() {
  constexpr int CAP = 4;
  constexpr int OVERFLOW_COUNT = 3;
  alignas(std::max_align_t) static uint8_t
      buf[Filter::World::Trails<CAP>::STORAGE_BYTES];
  Arena arena(buf, sizeof(buf));
  Filter::World::Trails<CAP> trails(/*lifetime=*/100);
  trails.init_storage(arena);

  auto noop = [](const math::Vector &, const Pixel &, float, float) {};
  math::Vector pushed[CAP + OVERFLOW_COUNT];
  for (int i = 0; i < CAP + OVERFLOW_COUNT; ++i) {
    pushed[i] =
        math::Vector(static_cast<float>(i + 1), 1.0f, 0.5f).normalized();
    trails.plot(pushed[i], Pixel(1, 1, 1), 0.0f, 1.0f, noop);
  }
  HS_EXPECT_EQ(trails.size(), (size_t)CAP);

  auto trail = [](const math::Vector &, float) {
    return Color4(Pixel(60000, 60000, 60000), 1.0f);
  };
  std::vector<math::Vector> decoded;
  trails.flush(WorldTrailRef(trail), 1.0f,
               [&](const math::Vector &v, const Pixel &, float, float) {
                 decoded.push_back(v);
               });
  HS_EXPECT_SIZE_OR_RETURN(decoded, CAP);
  auto matches = [&](const math::Vector &want) {
    int n = 0;
    for (const math::Vector &v : decoded)
      if (approx_vec(v, want, SNORM3_COMPONENT_BOUND))
        ++n;
    return n;
  };
  // Each overflow push replaces the newest slot; the oldest Cap - 1 survive.
  for (int i = 0; i < CAP + OVERFLOW_COUNT; ++i) {
    const bool kept = i < CAP - 1 || i == CAP + OVERFLOW_COUNT - 1;
    HS_EXPECT_EQ(matches(pushed[i]), (kept ? 1 : 0));
  }
}

/**
 * @brief Verifies each flush decrements an entry's ttl and the entry is popped
 *        once ttl reaches 0.
 */
inline void test_world_trails_ttl_expiry() {
  constexpr int CAP = 4;
  alignas(std::max_align_t) static uint8_t
      buf[Filter::World::Trails<CAP>::STORAGE_BYTES];
  Arena arena(buf, sizeof(buf));
  Filter::World::Trails<CAP> trails(/*lifetime=*/2);
  trails.init_storage(arena);

  auto noop = [](const math::Vector &, const Pixel &, float, float) {};
  trails.plot(math::Vector(0, 1, 0), Pixel(1, 1, 1), 0.0f, 1.0f,
              noop); // ttl = 2
  HS_EXPECT_EQ(trails.size(), (size_t)1);

  auto trail = [](const math::Vector &, float) {
    return Color4(Pixel(1, 1, 1), 1.0f);
  };
  auto sink = [](const math::Vector &, const Pixel &, float, float) {};
  trails.flush(WorldTrailRef(trail), 1.0f, sink); // ttl 2 -> 1, alive
  HS_EXPECT_EQ(trails.size(), (size_t)1);
  trails.flush(WorldTrailRef(trail), 1.0f, sink); // ttl 1 -> 0, popped
  HS_EXPECT_EQ(trails.size(), (size_t)0);
}

/**
 * @brief Verifies set_lifetime() caps buffered World::Trails ttl and restarts
 *        fade progress at zero for points above the new lifetime.
 */
inline void test_world_trails_set_lifetime_caps_ttl() {
  constexpr int CAP = 8;
  alignas(std::max_align_t) static uint8_t
      buf[Filter::World::Trails<CAP>::STORAGE_BYTES];
  Arena arena(buf, sizeof(buf));
  Filter::World::Trails<CAP> trails(/*lifetime=*/10);
  trails.init_storage(arena);

  const math::Vector v0 = math::Vector(0.3f, -0.6f, 0.74f).normalized();
  trails.plot(
      v0, Pixel(100, 100, 100), 0.0f, 1.0f,
      [](const math::Vector &, const Pixel &, float, float) {}); // ttl = 10

  trails.set_lifetime(2);

  float captured_t = -999.0f;
  auto trail = [&](const math::Vector &, float t) {
    captured_t = t;
    return Color4(Pixel(60000, 60000, 60000), 1.0f);
  };
  trails.flush(WorldTrailRef(trail), 1.0f,
               [](const math::Vector &, const Pixel &, float, float) {});

  HS_EXPECT_EQ(captured_t, 0.0f);
  trails.flush(WorldTrailRef(trail), 1.0f,
               [](const math::Vector &, const Pixel &, float, float) {});
  HS_EXPECT_NEAR(captured_t, 0.5f, 1e-6f);
  captured_t = -1.0f;
  trails.flush(WorldTrailRef(trail), 1.0f,
               [](const math::Vector &, const Pixel &, float, float) {});
  HS_EXPECT_EQ(captured_t, -1.0f);
}

/**
 * @brief Verifies flush() reclaims a dead mid-buffer item (heterogeneous TTLs),
 *        not just dead items at the head.
 * @details A short-lived point buffered behind a long-lived older one dies in
 *          the middle of the array; flush()'s swap-remove cull frees its slot, so
 *          live capacity is preserved and the next plot() fills the freed slot
 *          without evicting any live point.
 */
inline void test_world_trails_midbuffer_expiry_reclaims_slot() {
  constexpr int CAP = 4;
  alignas(std::max_align_t) static uint8_t
      buf[Filter::World::Trails<CAP>::STORAGE_BYTES];
  Arena arena(buf, sizeof(buf));
  Filter::World::Trails<CAP> trails(/*lifetime=*/100);
  trails.init_storage(arena);

  // Orthogonal/antipodal unit vectors so int16-quantized decodes stay trivially
  // identifiable by dot product.
  const math::Vector P0(1, 0, 0), P1(0, 1, 0), P2(0, 0, 1), P3(-1, 0, 0),
      P4(0, -1, 0);
  auto noop = [](const math::Vector &, const Pixel &, float, float) {};

  trails.plot(P0, Pixel(1, 1, 1), 0.0f, 1.0f,
              noop); // ttl 100 — oldest, long-lived
  trails.plot(P1, Pixel(1, 1, 1), 99.0f, 1.0f,
              noop); // ttl 1 — dies on next flush
  trails.plot(P2, Pixel(1, 1, 1), 0.0f, 1.0f, noop); // ttl 100
  trails.plot(P3, Pixel(1, 1, 1), 0.0f, 1.0f, noop); // ttl 100
  HS_EXPECT_EQ(trails.size(), (size_t)CAP);          // [p0, p1, p2, p3] — full

  int live_drawn = 0;
  bool saw_p0 = false;
  auto trail = [&](const math::Vector &v, float) {
    ++live_drawn;
    if (math::dot(v, P0) > 0.9f)
      saw_p0 = true;
    return Color4(Pixel(1, 1, 1), 1.0f);
  };
  // p1 is drawn this frame (ttl 1, its final render) and then ages to 0. The
  // front (p0) is still alive; the swap-remove cull reclaims p1 mid-buffer.
  trails.flush(WorldTrailRef(trail), 1.0f, noop);
  HS_EXPECT_EQ(live_drawn, 4); // all 4 still live at emit time
  HS_EXPECT_TRUE(saw_p0);      // the oldest live point still draws
  HS_EXPECT_EQ(trails.size(), (size_t)(CAP - 1)); // dead p1's slot reclaimed

  // The reclaimed slot admits p4 without evicting any live point.
  trails.plot(P4, Pixel(1, 1, 1), 0.0f, 1.0f, noop);

  bool saw_p0_after = false, saw_p2_after = false, saw_p3_after = false,
       saw_p4_after = false;
  int drawn_after = 0;
  auto trail2 = [&](const math::Vector &v, float) {
    ++drawn_after;
    if (math::dot(v, P0) > 0.9f)
      saw_p0_after = true;
    if (math::dot(v, P2) > 0.9f)
      saw_p2_after = true;
    if (math::dot(v, P3) > 0.9f)
      saw_p3_after = true;
    if (math::dot(v, P4) > 0.9f)
      saw_p4_after = true;
    return Color4(Pixel(1, 1, 1), 1.0f);
  };
  trails.flush(WorldTrailRef(trail2), 1.0f, noop);
  HS_EXPECT_EQ(drawn_after, 4);
  HS_EXPECT_TRUE(saw_p0_after);
  HS_EXPECT_TRUE(saw_p2_after);
  HS_EXPECT_TRUE(saw_p3_after);
  HS_EXPECT_TRUE(saw_p4_after);
}

/**
 * @brief Verifies the Screen::Trails store / emit / decay lifecycle.
 */
inline void test_screen_trails_store_emit_decay() {
  constexpr int W = 32, MAXP = 16;
  alignas(std::max_align_t) static uint8_t
      buf[Filter::Screen::Trails<MAXP>::STORAGE_BYTES];
  Arena arena(buf, sizeof(buf));
  Filter::Screen::Trails<MAXP> trails(/*lifetime=*/3);
  trails.init_storage(arena);

  // Screen::Trails does not use the canvas passed to flush.
  hs_test::StubEffect fx(W, 8);
  Canvas c(fx);

  // age=1 (0<age<lifetime): forwarded this frame AND stored.
  int passthru = 0;
  float fwd_age = -1.0f;
  trails.plot(10.0f, 4.0f, Pixel(5, 6, 7), 1.0f, 1.0f,
              [&](float, float, const Pixel &, float a, float) {
                fwd_age = a;
                ++passthru;
              });
  HS_EXPECT_EQ(passthru, 1);
  HS_EXPECT_NEAR(fwd_age, 1.0f, 1e-6f); // forwarded verbatim

  auto trail = [](float, float, float) { return Color4(Pixel(9, 9, 9), 1.0f); };
  // Stored ttl = lifetime - age = 2. Each flush emits then decays (--ttl).
  int emitted = 0;
  auto counting_sink = [&](float, float, const Pixel &, float, float) {
    ++emitted;
  };
  trails.flush(c, ScreenTrailRef(trail), 1.0f, counting_sink); // emit, ttl 2->1
  HS_EXPECT_EQ(emitted, 1);
  emitted = 0;
  trails.flush(c, ScreenTrailRef(trail), 1.0f, counting_sink); // emit, ttl 1->0
  HS_EXPECT_EQ(emitted, 1);
  emitted = 0;
  trails.flush(c, ScreenTrailRef(trail), 1.0f, counting_sink); // decayed out
  HS_EXPECT_EQ(emitted, 0);
}

/**
 * @brief Verifies Screen::Trails clamps fade progress for a negative age.
 * @details Negative age seeds ttl above lifetime, giving unclamped t = -0.8.
 */
inline void test_screen_trails_negative_age_clamps_t() {
  constexpr int W = 32, MAXP = 8;
  alignas(std::max_align_t) static uint8_t
      buf[Filter::Screen::Trails<MAXP>::STORAGE_BYTES];
  Arena arena(buf, sizeof(buf));
  Filter::Screen::Trails<MAXP> trails(/*lifetime=*/10);
  trails.init_storage(arena);

  hs_test::StubEffect fx(W, 8);
  Canvas c(fx);
  trails.plot(4.0f, 2.0f, Pixel(100, 100, 100), -8.0f, 1.0f,
              [](float, float, const Pixel &, float, float) {}); // ttl = 18

  for (int frame = 0; frame <= 18; ++frame) {
    int calls = 0;
    auto trail = [&](float, float, float t) {
      ++calls;
      HS_EXPECT_NEAR(t, std::max(0.0f, (frame - 8.0f) / 10.0f), 1e-6f);
      return Color4(Pixel(60000, 60000, 60000), 1.0f);
    };
    trails.flush(c, ScreenTrailRef(trail), 1.0f,
                 [](float, float, const Pixel &, float, float) {});
    HS_EXPECT_EQ(calls, frame < 18 ? 1 : 0);
  }
}

/**
 * @brief Verifies Screen::Trails forwards an already-aged emission, matching
 *        World::Trails.
 * @details A point with 0 < age < lifetime is both passed through the current
 *          frame and seeded into storage. A point at/past lifetime is still
 *          forwarded, but ttl<=0 keeps it out of storage.
 */
inline void test_screen_trails_forwards_aged_emission() {
  constexpr int W = 32, MAXP = 16;
  alignas(std::max_align_t) static uint8_t
      buf[Filter::Screen::Trails<MAXP>::STORAGE_BYTES];
  Arena arena(buf, sizeof(buf));
  Filter::Screen::Trails<MAXP> trails(/*lifetime=*/5);
  trails.init_storage(arena);

  hs_test::StubEffect fx(W, 8);
  Canvas c(fx);
  auto trail = [](float, float, float) { return Color4(Pixel(9, 9, 9), 1.0f); };

  // 0 < age < lifetime: forwarded this frame and seeded.
  int fwd = 0;
  trails.plot(3.0f, 4.0f, Pixel(1, 2, 3), 2.0f, 1.0f,
              [&](float, float, const Pixel &, float, float) { ++fwd; });
  HS_EXPECT_EQ(fwd, 1);

  // age == lifetime: dead point is still forwarded, but ttl<=0 so not seeded.
  fwd = 0;
  trails.plot(7.0f, 4.0f, Pixel(1, 2, 3), 5.0f, 1.0f,
              [&](float, float, const Pixel &, float, float) { ++fwd; });
  HS_EXPECT_EQ(fwd, 1);

  // Only the live (age=2) point was seeded -> exactly one flush emission.
  int emitted = 0;
  trails.flush(c, ScreenTrailRef(trail), 1.0f,
               [&](float, float, const Pixel &, float, float) { ++emitted; });
  HS_EXPECT_EQ(emitted, 1);
}

/**
 * @brief Capacity overflow replaces the last slot and preserves the others.
 */
inline void test_screen_trails_at_capacity_replaces_last_slot() {
  constexpr int W = 32, MAXP = 4;
  alignas(std::max_align_t) static uint8_t
      buf[Filter::Screen::Trails<MAXP>::STORAGE_BYTES];
  Arena arena(buf, sizeof(buf));
  Filter::Screen::Trails<MAXP> trails(/*lifetime=*/100);
  trails.init_storage(arena);

  hs_test::StubEffect fx(W, 8);
  Canvas c(fx);
  auto noop = [](float, float, const Pixel &, float, float) {};
  for (int i = 0; i < MAXP + 1; ++i)
    trails.plot(static_cast<float>(i + 1), 2.0f, Pixel(1, 1, 1), 0.0f, 1.0f,
                noop);

  auto trail = [](float, float, float) {
    return Color4(Pixel(60000, 60000, 60000), 1.0f);
  };
  std::vector<float> emitted;
  trails.flush(c, ScreenTrailRef(trail), 1.0f,
               [&](float x, float, const Pixel &, float, float) {
                 emitted.push_back(x);
               });

  HS_EXPECT_SIZE_OR_RETURN(emitted, MAXP);
  std::sort(emitted.begin(), emitted.end());
  for (int i = 0; i < MAXP - 1; ++i)
    HS_EXPECT_EQ(emitted[i], static_cast<float>(i + 1));
  HS_EXPECT_EQ(emitted[MAXP - 1], static_cast<float>(MAXP + 1));
}

/** @brief Shortening screen trails caps remaining lifetime and fade progress. */
inline void test_screen_trails_set_lifetime_caps_ttl() {
  alignas(std::max_align_t)
      uint8_t buf[Filter::Screen::Trails<4>::STORAGE_BYTES];
  Arena arena(buf, sizeof(buf));
  Filter::Screen::Trails<4> trails(10);
  trails.init_storage(arena);
  hs_test::StubEffect fx(32, 8);
  Canvas canvas(fx);
  auto pass = [](float, float, const Pixel &, float, float) {};
  trails.plot(3.0f, 4.0f, Pixel(1, 2, 3), 0.0f, 1.0f, pass);
  trails.set_lifetime(2);
  std::vector<float> ages;
  auto trail = [&](float, float, float t) {
    ages.push_back(t);
    return Color4(Pixel(1, 2, 3), 1.0f);
  };
  for (int frame = 0; frame < 3; ++frame)
    trails.flush(canvas, ScreenTrailRef(trail), 1.0f, pass);
  HS_EXPECT_SIZE_OR_RETURN(ages, 2);
  HS_EXPECT_EQ(ages[0], 0.0f);
  HS_EXPECT_EQ(ages[1], 0.5f);
}

/** @brief Records opacities downstream of both trail stages. */
struct TrailAlphaProbe : Filter::Is2D {
  std::vector<float> alphas; ///< Opacities in emission order.

  /** @brief Captures one emission.
   * @param alpha Effective opacity. */
  void plot(float, float, const Pixel &, float, float alpha, auto &&) {
    alphas.push_back(alpha);
  }
};

/** @brief Checks trail seeding, emission floors and global opacity. */
inline void test_trails_alpha_gates() {
  alignas(std::max_align_t)
      uint8_t screen_buf[Filter::Screen::Trails<4>::STORAGE_BYTES];
  alignas(std::max_align_t)
      uint8_t world_buf[Filter::World::Trails<4>::STORAGE_BYTES];
  Arena screen_arena(screen_buf, sizeof(screen_buf));
  Arena world_arena(world_buf, sizeof(world_buf));
  using Screen = Filter::Screen::Trails<4>;
  using World = Filter::World::Trails<4>;
  Pipeline<32, 8, World, Screen, TrailAlphaProbe> pipe{World(10), Screen(10),
                                                       TrailAlphaProbe{}};
  auto &screen = pipe.get<Screen>();
  auto &world = pipe.get<World>();
  screen.init_storage(screen_arena);
  world.init_storage(world_arena);
  hs_test::StubEffect fx(32, 8);
  Canvas canvas(fx);
  int forwards = 0, emitted = 0;
  auto pass = [&](float, float, const Pixel &, float, float) { ++forwards; };
  screen.plot(1, 2, Pixel(1, 2, 3), 0, 0, pass);
  screen.plot(1, 2, Pixel(1, 2, 3), 0, Filter::TRAIL_EMIT_ALPHA_FLOOR, pass);
  HS_EXPECT_EQ(forwards, 2);
  auto visible = [](float, float, float) {
    return Color4(Pixel(1, 2, 3), 1.0f);
  };
  auto screen_emit = [&](float, float, const Pixel &, float, float) {
    ++emitted;
  };
  screen.flush(canvas, ScreenTrailRef(visible), 1, screen_emit);
  HS_EXPECT_EQ(emitted, 0);
  screen.plot(1, 2, Pixel(1, 2, 3), 0, 1, pass);
  world.plot(math::X_AXIS, Pixel(1, 2, 3), 0, 1,
             [](const math::Vector &, const Pixel &, float, float) {});
  for (float alpha : {0.0f, Filter::TRAIL_EMIT_ALPHA_FLOOR, 1.0f}) {
    emitted = 0;
    auto screen_trail = [=](float, float, float) {
      return Color4(Pixel(1, 2, 3), alpha);
    };
    auto world_trail = [=](const math::Vector &, float) {
      return Color4(Pixel(1, 2, 3), alpha);
    };
    screen.flush(canvas, ScreenTrailRef(screen_trail), 1, screen_emit);
    world.flush(
        WorldTrailRef(world_trail), 1,
        [&](const math::Vector &, const Pixel &, float, float) { ++emitted; });
    HS_EXPECT_EQ(emitted, alpha == 1.0f ? 2 : 0);
  }

  auto half_screen = [](float, float, float) {
    return Color4(Pixel(1, 2, 3), 0.5f);
  };
  auto half_world = [](const math::Vector &, float) {
    return Color4(Pixel(1, 2, 3), 0.5f);
  };
  emitted = 0;
  world.flush(WorldTrailRef(half_world), 0.5f,
              [&](const math::Vector &, const Pixel &, float, float alpha) {
                ++emitted;
                HS_EXPECT_EQ(alpha, 0.25f);
              });
  HS_EXPECT_EQ(emitted, 1);
  screen.flush(canvas, ScreenTrailRef(half_screen), 0.5f,
               [&](float, float, const Pixel &, float, float alpha) {
                 ++emitted;
                 HS_EXPECT_EQ(alpha, 0.25f);
               });
  HS_EXPECT_EQ(emitted, 2);

  pipe.flush(canvas, WorldTrailRef(half_world), ScreenTrailRef(half_screen),
             0.5f);
  const auto &alphas = pipe.get<TrailAlphaProbe>().alphas;
  HS_EXPECT_EQ(alphas.size(), size_t{3}); // World replay also seeds the screen.
  for (float alpha : alphas)
    HS_EXPECT_EQ(alpha, 0.25f);
}

/** @brief Drains a pipeline carrying history in both domains, world first. */
inline void test_mixed_domain_flush_drains_both_buffers() {
  constexpr int W = 32, H = 16, CAP = 8, MAXP = 64, LIFETIME = 3;
  alignas(std::max_align_t) static uint8_t
      buf[Filter::World::Trails<CAP>::STORAGE_BYTES +
          Filter::Screen::Trails<MAXP>::STORAGE_BYTES +
          alignof(std::max_align_t) - 1];
  Arena arena(buf, sizeof(buf));
  using WorldTrails = Filter::World::Trails<CAP>;
  using ScreenTrails = Filter::Screen::Trails<MAXP>;

  Pipeline<W, H, WorldTrails, ScreenTrails> pipe{WorldTrails(LIFETIME),
                                                 ScreenTrails(LIFETIME)};
  pipe.get<WorldTrails>().init_storage(arena);
  pipe.get<ScreenTrails>().init_storage(arena);

  hs_test::StubEffect fx(W, H);
  Canvas c(fx);

  pipe.plot(c, math::Vector(0.3f, -0.6f, 0.74f).normalized(), Pixel(1, 2, 3),
            0.0f, 1.0f);
  HS_EXPECT_EQ(pipe.get<WorldTrails>().size(), (size_t)1);

  int world_emits = 0, screen_emits = 0;
  auto world_trail = [&](const math::Vector &, float) {
    ++world_emits;
    return Color4(Pixel(9, 9, 9), 1.0f);
  };
  auto screen_trail = [&](float, float, float) {
    ++screen_emits;
    return Color4(Pixel(9, 9, 9), 1.0f);
  };

  // The original point plus one re-emission per frame, seeded at ttl 3, 2, 1.
  constexpr int EXPECTED_SCREEN[LIFETIME] = {2, 3, 4};
  for (int frame = 0; frame < LIFETIME; ++frame) {
    world_emits = screen_emits = 0;
    pipe.flush(c, WorldTrailRef(world_trail), ScreenTrailRef(screen_trail),
               1.0f);
    HS_EXPECT_EQ(world_emits, 1);
    HS_EXPECT_EQ(screen_emits, EXPECTED_SCREEN[frame]);
  }

  // ttl reached 0 on the last pass: the world buffer aged out.
  HS_EXPECT_EQ(pipe.get<WorldTrails>().size(), (size_t)0);

  world_emits = screen_emits = 0;
  pipe.flush(c, WorldTrailRef(world_trail), ScreenTrailRef(screen_trail), 1.0f);
  HS_EXPECT_EQ(world_emits, 0);
  HS_EXPECT_EQ(screen_emits, 0);
}

/** @brief Identity world stage recording the norms and last point it sees.
 *  @tparam UNIT Whether it declares unit-length input. */
template <bool UNIT> struct NormProbe : Filter::Is3D {
  static constexpr bool requires_unit_world_input = UNIT;   ///< Declared input.
  static constexpr bool world_transform_is_identity = true; ///< Passes unmoved.
  float worst = 0.0f;  ///< Largest |norm - 1| seen.
  int seen = 0;        ///< Points seen.
  math::Vector last{}; ///< Last point seen.
  /** @brief Records and forwards one point.
   * @tparam PassFnT Downstream callback.
   * @param v Point.
   * @param c Colour.
   * @param age Trail age.
   * @param alpha Opacity.
   * @param pass Downstream callback. */
  template <typename PassFnT>
  void plot(const math::Vector &v, const Pixel &c, float age, float alpha,
            PassFnT &&pass) {
    worst = fmaxf(worst, fabsf(v.magnitude() - 1.0f));
    ++seen;
    last = v;
    pass(v, c, age, alpha);
  }
};

/** @brief World::Trails ahead of World::Mobius re-emit unit points, each
 *         mapped where Mobius maps its source point. */
inline void test_world_trails_renormalize_ahead_of_unit_input() {
  constexpr int W = 32, H = 16, CAP = 8;
  hs_test::reset_globals();
  using Trails = Filter::World::Trails<CAP>;
  using Mobius = Filter::World::Mobius;
  const math::MobiusParams shift(1, 0, 0.4f, -0.2f, 0, 0, 1, 0);
  Render::MobiusPlacement placement(shift);
  placement.advance();
  Pipeline<W, H, Trails, NormProbe<true>, Mobius, NormProbe<false>,
           Filter::Screen::AntiAlias<W, H>>
      unit{Trails(4), NormProbe<true>{}, Mobius(placement), NormProbe<false>{},
           Filter::Screen::AntiAlias<W, H>()};
  unit.init_storage(persistent_arena);
  Pipeline<W, H, Trails, NormProbe<false>> raw{Trails(4), NormProbe<false>{}};
  raw.init_storage(persistent_arena);
  hs_test::StubEffect fx(W, H);
  Canvas canvas(fx);
  auto trail = [](const math::Vector &, float) {
    return Color4(Pixel(9, 9, 9), 1.0f);
  };
  float worst_map = 0.0f;
  for (int i = 0; i < 16; ++i) {
    const float phase = 0.7f * static_cast<float>(i);
    const math::Vector source =
        math::Vector(cosf(phase), 0.3f * sinf(1.9f * phase), sinf(phase))
            .normalized();
    unit.plot(canvas, source, Pixel(1, 2, 3), 0.0f, 1.0f);
    raw.plot(canvas, source, Pixel(1, 2, 3), 0.0f, 1.0f);
    auto &input = unit.get<NormProbe<true>>();
    const auto &output = unit.get<NormProbe<false>>();
    const int live = static_cast<int>(unit.get<Trails>().size());
    HS_EXPECT_GT(live, 0);
    const int input_before = input.seen, output_before = output.seen;
    input.worst = 0.0f;
    unit.flush(canvas, WorldTrailRef(trail), 1.0f);
    raw.flush(canvas, WorldTrailRef(trail), 1.0f);
    HS_EXPECT_EQ(input.seen - input_before, live);
    HS_EXPECT_EQ(output.seen - output_before, live);
    HS_EXPECT_LT(input.worst, 2.5e-7f);
    worst_map = fold_worst(
        worst_map,
        (output.last - math::mobius_transform(source, shift)).magnitude());
  }
  HS_EXPECT_GT(raw.get<NormProbe<false>>().worst, 4.0f * 2.5e-7f);
  HS_EXPECT_LT(worst_map, 1e-4f);
}

/**
 * @brief Checks that a history stage ahead of Pixel::Feedback flushes onto the
 *        feedback frame: the frame equals the feedback composite with the
 *        trail emission plotted over it, and differs from the bare composite.
 * @param make Builds the trailed pipeline from a style.
 * @param seed Plots the trail's source sample through a prepared frame.
 * @param flush Flushes a prepared trailed frame's history.
 * @param emit Plots the trail emission through a prepared feedback frame.
 */
template <int W, int H, typename MakeFn, typename SeedFn, typename FlushFn,
          typename EmitFn>
void check_trails_ahead_of_feedback(MakeFn &&make, SeedFn &&seed,
                                    FlushFn &&flush, EmitFn &&emit) {
  hs_test::reset_globals();
  auto style = unity_feedback_style();
  using Feedback = Filter::Pixel::Feedback<W, H>;
  using Reference = Pipeline<W, H, Filter::Screen::AntiAlias<W, H>, Feedback>;
  auto trailed = make(style);
  Reference reference{Filter::Screen::AntiAlias<W, H>(), Feedback(style)};
  Reference bare{Filter::Screen::AntiAlias<W, H>(), Feedback(style)};
  trailed.init_storage(persistent_arena);
  reference.init_storage(persistent_arena);
  bare.init_storage(persistent_arena);
  const auto run = [&](auto &pipeline, auto &&last_frame) {
    hs_test::StubEffect effect(W, H);
    {
      Canvas canvas(effect);
      for (int y = 4; y <= 11; ++y)
        for (int x = 0; x < W; ++x)
          canvas(x, y) = Pixel(20000, 30000, 40000);
    }
    effect.advance_display();
    {
      Canvas canvas(effect);
      seed(pipeline.begin_frame(canvas, 1.0f), canvas);
    }
    effect.advance_display();
    {
      Canvas canvas(effect);
      last_frame(pipeline.begin_frame(canvas, 1.0f), canvas);
    }
    effect.advance_display();
    std::vector<Pixel> frame;
    capture_frame<W, H>(effect, frame);
    return frame;
  };
  const std::vector<Pixel> got = run(trailed, flush);
  const std::vector<Pixel> want = run(reference, emit);
  const std::vector<Pixel> composite = run(bare, [](auto &, Canvas &) {});
  int trail_pixels = 0;
  for (size_t i = 0; i < got.size(); ++i) {
    HS_EXPECT_EQ(got[i], want[i]);
    trail_pixels += got[i] != composite[i];
  }
  HS_EXPECT_GT(trail_pixels, 0);
}

/** @brief Screen::Trails and World::Trails ahead of Pixel::Feedback land
 *         their re-emissions on the feedback frame. */
inline void test_trails_ahead_of_feedback_land_on_its_frame() {
  constexpr int W = 32, H = 16, CAP = 8, LIFETIME = 4;
  using Feedback = Filter::Pixel::Feedback<W, H>;
  using AntiAlias = Filter::Screen::AntiAlias<W, H>;
  const Pixel SOURCE(60000, 1000, 1000);
  const Color4 TRAIL(Pixel(1000, 60000, 1000), 0.5f);
  const float X = 10.25f, Y = 7.5f;
  auto screen_trail = [&](float, float, float) { return TRAIL; };
  auto world_trail = [&](const math::Vector &, float) { return TRAIL; };
  using ScreenTrails = Filter::Screen::Trails<CAP>;
  check_trails_ahead_of_feedback<W, H>(
      [&](::Feedback::Style &style) {
        return Pipeline<W, H, ScreenTrails, AntiAlias, Feedback>{
            ScreenTrails(LIFETIME), AntiAlias(), Feedback(style)};
      },
      [&](auto &frame, Canvas &canvas) {
        frame.plot(canvas, X, Y, SOURCE, 0.0f, 1.0f);
      },
      [&](auto &frame, Canvas &canvas) {
        frame.flush(canvas, ScreenTrailRef(screen_trail), 1.0f);
      },
      [&](auto &frame, Canvas &canvas) {
        frame.plot(canvas, X, Y, TRAIL.color, 0.0f, TRAIL.alpha);
      });
  using WorldTrails = Filter::World::Trails<CAP>;
  const math::Vector source = math::pixel_to_vector<W, H>(X, Y);
  const math::Vector stored = math::Snorm3::encode(source).decode();
  check_trails_ahead_of_feedback<W, H>(
      [&](::Feedback::Style &style) {
        return Pipeline<W, H, WorldTrails, AntiAlias, Feedback>{
            WorldTrails(LIFETIME), AntiAlias(), Feedback(style)};
      },
      [&](auto &frame, Canvas &canvas) {
        frame.plot(canvas, source, SOURCE, 0.0f, 1.0f);
      },
      [&](auto &frame, Canvas &canvas) {
        frame.flush(canvas, WorldTrailRef(world_trail), 1.0f);
      },
      [&](auto &frame, Canvas &canvas) {
        frame.plot(canvas, stored, TRAIL.color, 0.0f, TRAIL.alpha);
      });
}

/** @brief Seeds with no whole frame remaining are counted without replay. */
inline void test_world_trails_expired_seed_is_not_stored() {
  hs_test::reset_globals();
  Filter::World::Trails<4> trails(1);
  trails.init_storage(persistent_arena);
  int emitted = 0;
  auto color = [](const math::Vector &, float) {
    return Color4(Pixel(100, 200, 300), 1.0f);
  };
  auto collect = [&](const math::Vector &, const Pixel &, float, float) {
    ++emitted;
  };
  uint32_t submitted = 0;
  for (const float age : {1.0f, 0.75f}) {
    trails.plot(math::Y_AXIS, Pixel{}, age, 1.0f, collect);
    HS_EXPECT_EQ(trails.records(), ++submitted);
    HS_EXPECT_EQ(trails.size(), size_t{0});
  }
  emitted = 0;
  trails.flush(WorldTrailRef(color), 1.0f, collect);
  HS_EXPECT_EQ(emitted, 0);
}

/** @brief Timed fan-out records its source once and ages each replay once. */
inline void test_world_trails_timed_fanout_records_first_copy() {
  constexpr int W = 96, H = 20, CAPACITY = 16;
  hs_test::reset_globals();
  hs_test::StubEffect effect(W, H);
  math::Orientation<> orientation;
  Pipeline<W, H, Filter::World::Trails<CAPACITY>, Filter::World::Replicate<W>,
           Filter::World::Orient, Filter::Screen::AntiAlias<W, H>>
      pipeline(Filter::World::Trails<CAPACITY>(4),
               Filter::World::Replicate<W>(3),
               Filter::World::Orient(orientation),
               Filter::Screen::AntiAlias<W, H>());
  pipeline.init_storage(persistent_arena);
  Canvas canvas(effect);
  const auto source = math::Vector(0.3f, 0.4f, 0.5f).normalized();
  for (int copy = 0; copy < pipeline.copy_count(); ++copy) {
    pipeline.select_copy(copy);
    pipeline.plot_at(canvas, source, Pixel(100, 200, 300), 0.0f, 0.5f, 0.25f);
  }
  auto &trails = pipeline.get<Filter::World::Trails<CAPACITY>>();
  HS_EXPECT_EQ(trails.size(), size_t{1});
  HS_EXPECT_EQ(trails.records(), uint32_t{1});
  auto color = [](const math::Vector &, float) {
    return Color4(Pixel(100, 200, 300), 1.0f);
  };
  for (int frame = 0; frame < 4; ++frame) {
    int emitted = 0;
    std::array<int, 3> per_copy{};
    trails.flush_per_copy(
        WorldTrailRef(color), 1.0f, 3,
        [&](const math::Vector &v, const Pixel &, float age, float, int copy) {
          HS_EXPECT_VEC(v, source, 4e-5f);
          HS_EXPECT_EQ(age, static_cast<float>(frame));
          HS_EXPECT_GE(copy, 0);
          HS_EXPECT_LT(copy, 3);
          if (copy >= 0 && copy < 3)
            ++per_copy[copy];
          ++emitted;
        });
    HS_EXPECT_EQ(emitted, 3);
    for (int count : per_copy)
      HS_EXPECT_EQ(count, 1);
    HS_EXPECT_EQ(trails.size(), frame < 3 ? size_t{1} : size_t{0});
  }
  pipeline.select_copy(0);
  for (int i = 0; i < CAPACITY + 3; ++i)
    pipeline.plot_at(canvas, source, Pixel{}, 0.0f, 0.0f, 0.25f);
  HS_EXPECT_EQ(trails.size(), size_t{CAPACITY});
  HS_EXPECT_EQ(trails.records(), uint32_t{CAPACITY + 4});
  trails.set_lifetime(1);
  const uint32_t submitted = trails.records();
  pipeline.plot_at(canvas, source, Pixel{}, 0.75f, 0.0f, 0.25f);
  HS_EXPECT_EQ(trails.records(), submitted + 1);
}

} // namespace hs_test::filter_tests
