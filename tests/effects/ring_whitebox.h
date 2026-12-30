/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Growing and warped ring white-box cases. */
#pragma once

#include "effects/RingShower.h"
#include "effects/Thrusters.h"
#include "tests/effects/fixture.h"
#include "tests/effects/rings_temporal.h"

namespace hs_test::effects_tests {

/** @brief White-box accessor for the Thrusters warp curve and fire path. */
struct ThrustersWhiteBox {
  using FX = Thrusters<DEFAULT_W, DEFAULT_H>;
  using Slot = typename FX::ThrusterContext;

  /** @brief Checks the column-time main ring and spawned rings. */
  static void test_thrusters_temporal_rings() {
    enum class Scenario {
      MAIN_INNER_RADIUS = 0,
      MAIN_NO_HISTORY = 1,
      MAIN_FIRE_HOLD = 2,
      MAIN_FRAME_WRAP = 3,
      THRUSTER_MOTION = 4,
      THRUSTER_BIRTH = 5,
    };
    const ScopedTemporalSampling temporal_sampling(true);
    for (bool main_ring : {false, true}) {
      reset_globals();
      FX effect;
      effect.init();
      effect.ring_vec = math::Y_AXIS;
      effect.params.radius = 0.9f;
      effect.palette.rebake(dot_keyed(
          ProceduralPalette({1, 1, 1}, {0, 0, 0}, {1, 1, 1}, {0, 0, 0})));
      Slot slot;
      slot.reset(effect.orientation.get(), math::Y_AXIS);
      slot.age = 2;
      {
        Canvas canvas(effect);
        if (main_ring)
          effect.draw_ring(canvas, 1.0f);
        else
          effect.draw_thruster(canvas, slot, slot.radius_at(), 0.5f);
      }
      const auto pixels = RingTemporalOracle::pixels(effect);
      expect_arm_symmetric(pixels);
    }
    {
      reset_globals();
      FX effect;
      effect.init();
      effect.on_fire_thruster();
      for (int frame = 0; frame < 3; ++frame) {
        const auto pose = effect.orientation.get();
        const float amplitude = effect.amplitude;
        const float phase = effect.warp_phase;
        effect.draw_frame();
        effect.advance_display();
        const auto &previous = effect.ring_history.previous;
        HS_EXPECT_EQ(previous.pose, pose);
        HS_EXPECT_EQ(previous.amplitude, amplitude);
        HS_EXPECT_EQ(previous.phase, phase);
        HS_EXPECT_EQ(previous.frame, frame + 1);
      }
    }
    for (const auto &[scenario, label] : {
             std::pair{Scenario::MAIN_INNER_RADIUS, "main inner radius"},
             std::pair{Scenario::MAIN_NO_HISTORY, "main no history"},
             std::pair{Scenario::MAIN_FIRE_HOLD, "main fire during fade"},
             std::pair{Scenario::MAIN_FRAME_WRAP, "main frame wrap"},
             std::pair{Scenario::THRUSTER_MOTION, "thruster motion"},
             std::pair{Scenario::THRUSTER_BIRTH, "thruster birth"},
         })
      for (float direction : {-1.0f, 1.0f}) {
        if (!RingTemporalOracle::selected(static_cast<int>(scenario)))
          continue;
        const bool main_ring = scenario != Scenario::THRUSTER_MOTION &&
                               scenario != Scenario::THRUSTER_BIRTH;
        auto render = [=](bool timed, float t, RingTemporalOracle::Offset rows,
                          int segment) {
          reset_globals();
          hs::random().seed(137);
          FX effect;
          effect.init();
          effect.params.radius = scenario == Scenario::MAIN_INNER_RADIUS ? 0.63f
                                 : scenario == Scenario::MAIN_NO_HISTORY ? 1.37f
                                                                         : 1.0f;
          RingTemporalOracle::clip(effect, segment);
          const auto first = math::make_rotation(math::Y_AXIS, 0.13f);
          const auto last =
              math::make_rotation(math::Y_AXIS, direction * 0.04f) * first;
          effect.orientation.set(last);
          effect.amplitude = 0.45f;
          effect.warp_phase = 0.27f;
          effect.t_global = scenario == Scenario::MAIN_FRAME_WRAP ? 0 : 5;
          const auto previous = typename FX::RingEndpoint{
              first, 0.48f, 0.27f,
              scenario == Scenario::MAIN_FRAME_WRAP ? 31 : 4,
              scenario == Scenario::MAIN_FIRE_HOLD ? 0.1f : 1.0f};
          const bool has_history = scenario != Scenario::MAIN_NO_HISTORY;
          if (has_history)
            effect.ring_history.capture(previous);
          if (scenario == Scenario::MAIN_FIRE_HOLD)
            effect.on_fire_thruster();
          const auto current = typename FX::RingEndpoint{
              last, effect.amplitude, effect.warp_phase, effect.t_global,
              scenario == Scenario::MAIN_FIRE_HOLD ? 0.9f : 1.0f};
          auto start = has_history ? previous : current;
          if (scenario == Scenario::MAIN_FIRE_HOLD) {
            start.amplitude = current.amplitude;
            start.phase = current.phase;
            start.frame = current.frame;
          }
          Slot slot;
          slot.reset(effect.orientation.get(),
                     math::Vector(direction, 0.7f, 0.02f).normalized());
          slot.age = scenario == Scenario::THRUSTER_BIRTH ? 0 : 2;
          const float age =
              scenario == Scenario::THRUSTER_BIRTH ? 0.0f : 1.0f + t;
          const int stride =
              main_ring
                  ? 1
                  : Plot::Ring::timed_stride<DEFAULT_W>(
                        Slot::RADIUS_MAX *
                            (scenario == Scenario::THRUSTER_BIRTH ? 1.0f
                                                                  : 2.0f) /
                            Slot::RADIUS_GROW_FRAMES,
                        Slot::RADIUS_MAX * (slot.age + 1.0f) /
                            Slot::RADIUS_GROW_FRAMES);
          {
            Canvas canvas(effect);
            if (timed) {
              Spacetime::geometry_counters = {};
              if (main_ring)
                effect.draw_ring(canvas, current.opacity);
              else
                effect.draw_thruster(
                    canvas, slot, slot.radius_at(),
                    1.0f - math::ease_out_expo(float(slot.age) / Slot::LIFE));
              RingTemporalOracle::counts(DEFAULT_W / stride);
            } else if (main_ring) {
              const auto basis =
                  math::make_basis(math::Quaternion(), effect.ring_vec);
              auto warp = [](int i, const auto &state) {
                const double spatial =
                    std::sin(2.0 * FX::WARP_SPATIAL_CYCLES *
                                 double(math::PI_F) * i / DEFAULT_W -
                             double(math::PI_F) / 2 + state.phase);
                const double temporal = std::sin(
                    2.0 * FX::WARP_TEMPORAL_CYCLES * double(math::PI_F) *
                        state.frame / FX::WARP_PERIOD_FRAMES -
                    double(math::PI_F) / 2);
                return spatial * temporal * state.amplitude;
              };
              auto vertex = [&](int i, float time) {
                const double polar =
                    double(effect.params.radius) * double(math::PI_F) / 2 +
                    (1 - time) * warp(i, start) + time * warp(i, current);
                return math::rotate(RingTemporalOracle::vertex(basis, i, polar),
                                    math::slerp(start.pose, last, time));
              };
              auto shade = [&](const math::Vector &v, Fragment &f) {
                f.color =
                    Color4(effect.palette.get_color(dot_key(v.x)),
                           effect.params.alpha *
                               std::lerp(start.opacity, current.opacity, t));
              };
              RingTemporalOracle::frozen(canvas, vertex, shade, rows, t,
                                         stride);
            } else {
              const auto basis = math::make_basis(slot.pose, slot.point);
              auto vertex = [&](int i, float time) {
                const float at =
                    scenario == Scenario::THRUSTER_BIRTH ? 0.0f : 1.0f + time;
                return RingTemporalOracle::vertex(
                    basis, i,
                    Slot::RADIUS_MAX * (at + 1.0) / Slot::RADIUS_GROW_FRAMES *
                        double(math::PI_F) / 2);
              };
              auto shade = [&](const math::Vector &, Fragment &f) {
                const float opacity =
                    1.0f - math::ease_out_expo(age / Slot::LIFE);
                f.color = Color4(CRGB(255, 255, 255));
                f.color.color = f.color.color * opacity;
                f.color.alpha = opacity * effect.params.alpha;
              };
              RingTemporalOracle::frozen(canvas, vertex, shade, rows, t,
                                         stride);
            }
          }
          return RingTemporalOracle::pixels(effect);
        };
        char name[80];
        std::snprintf(name, sizeof(name),
                      "Thrusters scenario=%s(%d) direction=%.0f", label,
                      static_cast<int>(scenario), direction);
        RingTemporalOracle::compare(render, name,
                                    scenario != Scenario::MAIN_NO_HISTORY &&
                                        scenario != Scenario::THRUSTER_BIRTH);
      }
  }

  /**
   * @brief `warp_decay` decreases monotonically to within tolerance of zero at t=1.
   */
  static void test_warp_endpoints() {
    HS_EXPECT_GT(FX::warp_decay(0.0f), 0.0f);
    float previous = FX::warp_decay(0.0f);
    for (int i = 1; i <= 64; ++i) {
      const float decay = FX::warp_decay(i / 64.0f);
      HS_EXPECT_LE(decay, previous);
      previous = decay;
    }
    HS_EXPECT_NEAR(FX::warp_decay(1.0f), 0.0f, 1e-6f);
  }

  /**
   * @brief Verifies one fire spawns two thrusters a half turn apart on the ring.
   */
  static void test_fire_spawns_opposed_pair() {
    reset_globals();
    FX effect;
    effect.init();

    effect.warp_phase = 0.0f;
    effect.t_global = 0;
    effect.amplitude = 0.3f;
    // Both waves start at their trough, so their product is one.
    const float polar =
        effect.params.radius * math::PI_F / 2 + effect.amplitude;
    effect.on_fire_thruster();
    HS_EXPECT_SIZE_OR_RETURN(effect.thrusters, 2);
    for (int i = 0; i < 2; ++i)
      HS_EXPECT_NEAR(math::dot(effect.thrusters[i].point, effect.ring_vec),
                     cosf(polar), 1e-4f);

    const math::Vector a =
        azimuth_dir(effect.thrusters[0].point, effect.ring_vec);
    const math::Vector b =
        azimuth_dir(effect.thrusters[1].point, effect.ring_vec);
    HS_EXPECT_NEAR(math::dot(a, b), -1.0f, 1e-4f);
  }

  /**
   * @brief Verifies a collapsed ring still fires.
   * @details At a sub-microradian polar angle, both thrust points nearly
   *          coincide with ring_vec, triggering the spin-axis fallback.
   */
  static void test_collapsed_ring_falls_back_to_a_spin_axis() {
    reset_globals();
    FX effect;
    effect.init();

    effect.params.radius = 1e-7f;
    effect.on_fire_thruster();
    HS_EXPECT_SIZE_OR_RETURN(effect.thrusters, 2);
    HS_EXPECT_NEAR(math::dot(effect.thrusters[0].point, effect.ring_vec), 1.0f,
                   1e-6f);
    HS_EXPECT_NEAR(math::dot(effect.thrusters[1].point, effect.ring_vec), 1.0f,
                   1e-6f);
  }

  /**
   * @brief Verifies the slot pool saturates and evicts whole fires in order.
   */
  static void test_fifo_evicts_the_oldest_pair() {
    reset_globals();
    FX effect;
    effect.init();

    constexpr size_t CAPACITY = effect.thrusters.capacity();
    constexpr int FIRES = CAPACITY / 2 + 1;
    math::Vector lead[FIRES];
    for (int fire = 0; fire < FIRES; ++fire) {
      effect.on_fire_thruster();
      const size_t spawned = 2u * static_cast<size_t>(fire + 1);
      const size_t expected = spawned < CAPACITY ? spawned : CAPACITY;
      HS_EXPECT_EQ(effect.thrusters.size(), expected);
      // The fire's first spawn: back() is its opposed twin.
      lead[fire] = effect.thrusters[effect.thrusters.size() - 2].point;
    }
    // The last fire pushed two slots into a full pool, retiring fire 0's pair
    // and leaving fire 1's first slot at the front.
    HS_EXPECT_NEAR(math::dot(effect.thrusters.front().point, lead[1]), 1.0f,
                   1e-6f);
  }

  /**
   * @brief Verifies draw_frame retires the expired prefix and ages the rest.
   */
  static void test_expired_slots_retire_by_pair() {
    reset_globals();
    FX effect;
    effect.init();

    effect.on_fire_thruster();
    effect.on_fire_thruster();
    HS_EXPECT_SIZE_OR_RETURN(effect.thrusters, 4);

    // The first fire's pair is spent; the second's has one frame left.
    effect.thrusters[0].age = Slot::LIFE;
    effect.thrusters[1].age = Slot::LIFE;
    effect.thrusters[2].age = Slot::LIFE - 1;
    effect.thrusters[3].age = Slot::LIFE - 1;

    effect.draw_frame();
    effect.advance_display();
    HS_EXPECT_SIZE_OR_RETURN(effect.thrusters, 2);
    HS_EXPECT_EQ(effect.thrusters.front().age, Slot::LIFE);

    effect.draw_frame();
    effect.advance_display();
    HS_EXPECT_TRUE(effect.thrusters.is_empty());
  }

private:
  /** @brief Unit azimuth of @p p about @p axis, with the radial warp removed. */
  static math::Vector azimuth_dir(const math::Vector &p,
                                  const math::Vector &axis) {
    return (p - axis * math::dot(p, axis)).normalized();
  }
};

/** @brief White-box accessor for RingShower's ring slots. */
struct RingShowerWhiteBox {
  /** @brief Checks growth, fade, first draws and recycled slots at column time. */
  static void test_ring_shower_temporal_rings() {
    enum class Scenario {
      YOUNG_GROWTH = 0,
      NO_HISTORY = 1,
      RESPAWN = 2,
      FINAL_FRAME_HOLD = 3,
      MATURE_GROWTH = 4,
      SHORT_LIFE_GROWTH = 5,
    };
    using FX = RingShower<DEFAULT_W, DEFAULT_H>;
    const ScopedTemporalSampling temporal_sampling(true);
    {
      reset_globals();
      FX effect;
      effect.init();
      auto &ring = effect.rings[0];
      ring.normal = math::Y_AXIS;
      ring.life = 64;
      ring.age = 30;
      ring.has_history = true;
      ring.palette.rebake(dot_keyed(
          ProceduralPalette({1, 1, 1}, {0, 0, 0}, {1, 1, 1}, {0, 0, 0})));
      {
        Canvas canvas(effect);
        effect.draw_ring(canvas, ring);
      }
      const auto pixels = RingTemporalOracle::pixels(effect);
      expect_arm_symmetric(pixels);
    }
    for (const auto &[scenario, label] : {
             std::pair{Scenario::YOUNG_GROWTH, "young growth"},
             std::pair{Scenario::NO_HISTORY, "no history"},
             std::pair{Scenario::RESPAWN, "respawn"},
             std::pair{Scenario::FINAL_FRAME_HOLD, "final frame hold"},
             std::pair{Scenario::MATURE_GROWTH, "mature growth"},
             std::pair{Scenario::SHORT_LIFE_GROWTH, "short life growth"},
         })
      for (float direction : {-1.0f, 1.0f}) {
        if (!RingTemporalOracle::selected(static_cast<int>(scenario)))
          continue;
        auto render = [=](bool timed, float t, RingTemporalOracle::Offset rows,
                          int segment) {
          reset_globals();
          hs::random().seed(137);
          FX effect;
          effect.init();
          RingTemporalOracle::clip(effect, segment);
          auto &ring = effect.rings[0];
          ring.life = 64;
          ring.age = scenario == Scenario::YOUNG_GROWTH ? 3 : 32;
          if (scenario == Scenario::SHORT_LIFE_GROWTH) {
            ring.life = 8;
            ring.age = 3;
          }
          ring.has_history = scenario != Scenario::NO_HISTORY;
          if (scenario == Scenario::RESPAWN) {
            ring.age = ring.life;
            effect.spawn_ring();
            ring.life = 64;
          }
          if (scenario == Scenario::FINAL_FRAME_HOLD)
            ring.age = ring.life - 1;
          ring.normal = math::Vector(direction, 0.7f, 0.02f).normalized();
          const float start = scenario == Scenario::NO_HISTORY ||
                                      scenario == Scenario::RESPAWN ||
                                      scenario == Scenario::FINAL_FRAME_HOLD
                                  ? float(ring.age)
                                  : float(ring.age - 1);
          const float age = start + (float(ring.age) - start) * t;
          constexpr float RADIUS_MAX = FX::Ring::RADIUS_MAX;
          const int stride = Plot::Ring::timed_stride<DEFAULT_W>(
              RADIUS_MAX * (start + 1.0f) / ring.life,
              RADIUS_MAX * (ring.age + 1.0f) / ring.life);
          const auto basis = math::make_basis(math::Quaternion(), ring.normal);
          {
            Canvas canvas(effect);
            if (timed) {
              Spacetime::geometry_counters = {};
              effect.draw_ring(canvas, ring);
              RingTemporalOracle::counts(DEFAULT_W / stride);
            } else {
              auto vertex = [&](int i, float time) {
                const float at = start + (float(ring.age) - start) * time;
                return RingTemporalOracle::vertex(basis, i,
                                                  RADIUS_MAX * (at + 1.0) /
                                                      ring.life *
                                                      double(math::PI_F) / 2);
              };
              auto shade = [&](const math::Vector &v, Fragment &f) {
                f.color = ring.palette.get(dot_key(v.x));
                f.color.alpha *=
                    hs::clamp((age + 1.0f) / FX::Ring::FADE_IN_FRAMES, 0.0f,
                              1.0f) *
                    effect.params.alpha;
              };
              RingTemporalOracle::frozen(canvas, vertex, shade, rows, t,
                                         stride);
            }
          }
          return RingTemporalOracle::pixels(effect);
        };
        char name[80];
        std::snprintf(name, sizeof(name),
                      "RingShower scenario=%s(%d) direction=%.0f", label,
                      static_cast<int>(scenario), direction);
        RingTemporalOracle::compare(render, name,
                                    scenario == Scenario::YOUNG_GROWTH ||
                                        scenario == Scenario::MATURE_GROWTH ||
                                        scenario ==
                                            Scenario::SHORT_LIFE_GROWTH);
      }
  }

  /**
   * @brief Verifies radius_at hits RADIUS_MAX on the final frame and is non-zero
   *        on the first.
   */
  static void test_radius_endpoints() {
    using RS = RingShower<DEFAULT_W, DEFAULT_H>;
    typename RS::Ring ring;
    ring.life = 50;
    ring.age = ring.life - 1; // final visible frame: age+1 == life -> t == 1
    HS_EXPECT_NEAR(ring.radius_at(), RS::Ring::RADIUS_MAX, 1e-5f);
    ring.age = 0; // first frame: one linear step in, not radius 0
    HS_EXPECT_GT(ring.radius_at(), 0.0f);
    HS_EXPECT_LT(ring.radius_at(), RS::Ring::RADIUS_MAX);
  }
};

} // namespace hs_test::effects_tests
