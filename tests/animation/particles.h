/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Particle motion and signed-axis equivalence tests. */

#include "core/animation/animation.h"
#include "tests/test_fixture.h"
#include "tests/vec_test_util.h"
#include "tests/test_harness.h"
#include "tests/animation/canvas_fixture.h"
#include <array>
#include <limits>

namespace hs_test::animation_tests {

// ============================================================================
// ParticleSystem
// ============================================================================

/**
 * @brief Verifies ParticleSystem::spawn adds particles and drops
 * spawns once the fixed pool is at capacity.
 */
inline void test_particle_system_spawn_and_capacity_guard() {
  static uint8_t buf[256 * 1024];
  Arena arena(buf, sizeof(buf));
  Animation::ParticleSystem<32, 4> ps; // CAPACITY = 4
  ps.init(arena);
  HS_EXPECT_EQ(static_cast<int>(ps.active()), 0);

  ps.spawn(math::Vector(1, 0, 0), math::Vector(0, 0, 0), 0);
  ps.spawn(math::Vector(0, 1, 0), math::Vector(0, 0, 0), 1);
  HS_EXPECT_EQ(static_cast<int>(ps.active()), 2);

  ps.spawn(math::Vector(0, 0, 1), math::Vector(0, 0, 0), 2);
  ps.spawn(math::Vector(-1, 0, 0), math::Vector(0, 0, 0), 3);
  HS_EXPECT_EQ(static_cast<int>(ps.active()), 4);
  HS_EXPECT_EQ(ps.dropped_spawns(), uint32_t{0});
  ps.spawn(math::Vector(0, -1, 0), math::Vector(0, 0, 0),
           4); // capacity is 4 — rejected
  HS_EXPECT_EQ(static_cast<int>(ps.active()), 4);
  HS_EXPECT_EQ(ps.dropped_spawns(), uint32_t{1});
}

/** @brief Particle storage policies clamp finite lifetimes and reject non-finite values. */
inline void test_particle_lifetime_storage_contract() {
  struct Case {
    float lifetime;
    uint16_t expected;
  };
  const Case cases[] = {{-1.0f, 0},
                        {0.0f, 0},
                        {0.99f, 0},
                        {1.0f, 1},
                        {123.75f, 123},
                        {65535.0f, 65535},
                        {65536.0f, 65535},
                        {std::numeric_limits<float>::quiet_NaN(), 0},
                        {std::numeric_limits<float>::infinity(), 0},
                        {-std::numeric_limits<float>::infinity(), 0}};
  for (const auto &test : cases) {
    Animation::Particle<8> trail;
    Animation::PointParticle point;
    trail.init(math::X_AXIS, {}, 17, test.lifetime);
    point.init(math::X_AXIS, {}, 17, test.lifetime);
    HS_EXPECT_EQ(trail.life, test.expected);
    HS_EXPECT_EQ(point.life, test.expected);
  }
}

/**
 * @brief Verifies both valid ParticleSystem lifetime boundaries are preserved.
 */
inline void test_particle_system_lifetime_boundaries() {
  static uint8_t buf[4096];
  {
    Arena arena(buf, sizeof(buf));
    Animation::ParticleSystem<32, 1> ps;
    ps.init(arena, 0.85f, 0.0f, 1.0f);
    HS_EXPECT_EQ(static_cast<int>(ps.max_life), 1);
  }
  {
    Arena arena(buf, sizeof(buf));
    Animation::ParticleSystem<32, 1> ps;
    ps.init(arena, 0.85f, 0.0f, 65535.0f);
    HS_EXPECT_EQ(static_cast<int>(ps.max_life), 65535);
  }
}

/**
 * @brief Verifies a particle is reclaimed as soon as its life reaches 0, even
 *        with recorded trail points, so the invisible history holds no slot.
 */
inline void test_particle_system_reclaims_at_life_expiry() {
  static uint8_t buf[256 * 1024];
  Arena arena(buf, sizeof(buf));
  Animation::ParticleSystem<32, 1> ps;
  // Gravity 0 + zero velocity isolates life expiry from physics kills.
  ps.init(arena, /*friction=*/0.85f, /*gravity=*/0.0f, /*max_life=*/3.0f);
  ps.spawn(math::Vector(1, 0, 0), math::Vector(0, 0, 0), 0);

  ps.step(fake_canvas());
  HS_EXPECT_EQ(static_cast<int>(ps.active()), 1);

  ps.step(fake_canvas());
  HS_EXPECT_EQ(static_cast<int>(ps.active()), 1);
  HS_EXPECT_GT(ps.pool[0].history.length(), (size_t)0);
  ps.step(fake_canvas());
  HS_EXPECT_EQ(static_cast<int>(ps.active()), 0);

  ps.spawn(math::Vector(0, 1, 0), math::Vector(0, 0, 0), 1);
  HS_EXPECT_EQ(static_cast<int>(ps.active()), 1);
  HS_EXPECT_EQ(ps.dropped_spawns(), (uint32_t)0);
}

/**
 * @brief Verifies an attractor removes a particle inside its kill_radius via
 * the kill check rather than by life expiry.
 */
inline void test_particle_system_attractor_kills_within_radius() {
  static uint8_t buf[256 * 1024];
  Arena arena(buf, sizeof(buf));
  Animation::ParticleSystem<32, 4> ps;
  ps.init(arena, /*friction=*/0.85f, /*gravity=*/0.001f, /*max_life=*/600.0f);
  ps.spawn(math::Vector(1, 0, 0), math::Vector(0, 0, 0), 0);
  // Attractor co-located (distance 0 < kill_radius): removed by the kill check,
  // not life expiry (life is 600).
  ps.add_attractor(math::Vector(1, 0, 0), /*strength=*/1.0f,
                   /*kill_radius=*/0.5f,
                   /*event_horizon=*/2.0f);
  HS_EXPECT_EQ(static_cast<int>(ps.active()), 1);

  ps.step(fake_canvas());
  HS_EXPECT_EQ(static_cast<int>(ps.active()), 0);
}

/**
 * @brief Verifies particle initialization, friction, lifetime and trail after one step.
 */
inline void test_particle_system_spawn_initializes_and_steps() {
  static uint8_t buf[256 * 1024];
  Arena arena(buf, sizeof(buf));
  Animation::ParticleSystem<32, 4> ps;
  // Zero gravity and no attractor isolate the particle's inertial step.
  ps.init(arena, /*friction=*/0.85f, /*gravity=*/0.0f, /*max_life=*/120.0f);

  const math::Vector POS(0.6f, 0.0f, 0.8f);
  const math::Vector VEL(0.0f, 0.01f, 0.0f);
  ps.spawn(POS, VEL, /*seed=*/42);
  HS_EXPECT_EQ(static_cast<int>(ps.active()), 1);

  const auto &p = ps.pool[0];
  HS_EXPECT_VEC(p.position, POS, 0.0f);
  HS_EXPECT_VEC(p.velocity, VEL, 0.0f);
  HS_EXPECT_EQ(static_cast<int>(p.color_seed), 42);
  HS_EXPECT_EQ(static_cast<int>(p.life), 120); // == system max_life
  HS_EXPECT_EQ(static_cast<int>(p.history_length()), 0);

  ps.step(fake_canvas());
  HS_EXPECT_EQ(static_cast<int>(ps.active()), 1);
  HS_EXPECT_NEAR(ps.pool[0].velocity.length(), 0.85f * VEL.length(), 1e-7f);
  HS_EXPECT_EQ(static_cast<int>(ps.pool[0].life), 119); // life-- per step
  HS_EXPECT_GT(static_cast<int>(ps.pool[0].history_length()), 0);
}

/** @brief Verifies sparse trails retain anchors at the configured cadence. */
inline void test_particle_system_sparse_trail_sampling() {
  static uint8_t buf[256 * 1024];
  Arena arena(buf, sizeof(buf));
  Animation::ParticleSystem<32, 1, 8, 8, 8, false, 3> ps;
  ps.init(arena, /*friction=*/0.85f, /*gravity=*/0.0f, /*max_life=*/30.0f);
  ps.spawn(math::Vector(1, 0, 0), math::Vector(0, 0, 0), 0);

  ps.step(fake_canvas());
  HS_EXPECT_EQ(ps.pool[0].history_length(), (size_t)1);
  for (int i = 0; i < 2; ++i)
    ps.step(fake_canvas());
  HS_EXPECT_EQ(ps.pool[0].history_length(), (size_t)1);

  ps.step(fake_canvas());
  HS_EXPECT_EQ(ps.pool[0].history_length(), (size_t)2);
  for (int i = 0; i < 18; ++i)
    ps.step(fake_canvas());
  HS_EXPECT_EQ(ps.pool[0].history_length(), (size_t)8);
}

/**
 * @brief Pins the strict attractor kill-radius boundary.
 * @details Probes the start-of-step distance at radius-0.01, radius and
 *          radius+0.01: only the inside particle is killed.
 */
inline void test_particle_system_attractor_kill_radius_boundary() {
  static uint8_t buf[256 * 1024];
  constexpr float KR = 0.5f;

  auto survives = [&](float dist) {
    Arena arena(buf, sizeof(buf));
    Animation::ParticleSystem<32, 4> ps;
    ps.init(arena, /*friction=*/0.85f, /*gravity=*/0.001f, /*max_life=*/600.0f);
    ps.spawn(math::Vector(1, 0, 0), math::Vector(0, 0, 0), 0);
    ps.add_attractor(math::Vector(1.0f + dist, 0, 0), /*strength=*/1.0f,
                     /*kill_radius=*/KR, /*event_horizon=*/0.0f);
    ps.step(fake_canvas());
    return ps.active() == 1;
  };

  HS_EXPECT_FALSE(survives(KR - 0.01f)); // inside the radius → killed
  HS_EXPECT_TRUE(survives(KR)); // exactly at the radius → survives (strict <)
  HS_EXPECT_TRUE(survives(KR + 0.01f));
}

/** @brief A resting particle inside the event horizon closes on the attractor
 *         by one motion cap per step. */
inline void test_particle_system_event_horizon_approach() {
  constexpr float START = 0.25f;
  uint8_t bytes[2048];
  Arena arena(bytes, sizeof(bytes));
  Animation::ParticleSystem<288, 1, 1, 1, 1> particles;
  particles.init(arena, 0.85f, 0.001f, 160.0f);
  particles.add_attractor(math::X_AXIS, /*strength=*/1.0f,
                          /*kill_radius=*/1e-4f, /*event_horizon=*/0.3f);
  particles.spawn({cosf(START), sinf(START), 0.0f}, math::Vector(), 0);
  const float cap = particles.motion_cap;
  HS_EXPECT_GT(START, 4.0f * cap);
  for (float angle = START; angle > cap;) {
    HS_CONTEXT("angle/cap", static_cast<int>(angle / cap));
    particles.step(fake_canvas());
    HS_EXPECT_EQ(particles.active(), 1);
    angle -= cap;
    const math::Vector &position = particles.pool[0].position;
    HS_EXPECT_NEAR(atan2f(position.y, position.x), angle, 1e-5f);
  }
}

/** @brief Particle system for signed-axis equivalence checks.
 * @tparam CAPACITY Particle pool capacity.
 * @tparam SIGNED_AXIS Enable signed-axis specialization. */
template <int CAPACITY, bool SIGNED_AXIS>
using AxisParticleSystem =
    Animation::ParticleSystem<288, CAPACITY, 23, 1, 6, SIGNED_AXIS>;

/** @brief Adds attractors along the signed coordinate axes.
 * @tparam PS Particle system type.
 * @param ps Destination system.
 * @param strength Attractor strength.
 * @param kill_radius Particle removal radius.
 * @param event_horizon Radius within which steering becomes radial. */
template <typename PS>
inline void add_signed_axis_attractors(PS &ps, float strength = 0.85f,
                                       float kill_radius = 0.003f,
                                       float event_horizon = 0.2f) {
  const math::Vector AXES[] = {math::X_AXIS,  -math::X_AXIS, math::Y_AXIS,
                               -math::Y_AXIS, math::Z_AXIS,  -math::Z_AXIS};
  for (const math::Vector &axis : AXES)
    ps.add_attractor(axis, strength, kill_radius, event_horizon);
}

/** @brief Surface motion preserves the tangent speed and caps its angular advance. */
inline void test_particle_surface_motion_contract() {
  const auto check = []<bool SignedAxis>() {
    for (float cap : {0.001f, 0.02f}) {
      for (float speed : {0.0f, 0.5e-6f, 1e-6f, 2e-6f, 0.005f, 0.1f, 2.0f}) {
        uint8_t bytes[2048];
        Arena arena(bytes, sizeof(bytes));
        Animation::ParticleSystem<288, 1, 1, 1, 6, SignedAxis> particles;
        particles.init(arena, 1.0f, 0.0f, 20.0f);
        particles.set_signed_axis_attractors(false);
        particles.motion_cap = cap;
        particles.spawn(math::X_AXIS, {0.0f, speed, 0.0f}, 17);
        particles.step(fake_canvas());
        const auto &particle = particles.pool[0];
        const float angle = speed > 1e-6f ? std::min(speed, cap) : 0.0f;
        HS_EXPECT_EQ(particles.active(), 1);
        HS_EXPECT_EQ(particle.life, 19);
        HS_EXPECT_NEAR(particle.position.x, cosf(angle), 3e-7f);
        HS_EXPECT_NEAR(particle.position.y, sinf(angle), 3e-7f);
        HS_EXPECT_EQ(particle.position.z, 0.0f);
        HS_EXPECT_NEAR(particle.velocity.x, -speed * sinf(angle), 5e-7f);
        HS_EXPECT_NEAR(particle.velocity.y, speed * cosf(angle), 5e-7f);
      }
    }
    uint8_t bytes[2048];
    Arena arena(bytes, sizeof(bytes));
    Animation::ParticleSystem<288, 1, 1, 1, 6, SignedAxis> particles;
    particles.init(arena, 1.0f, 0.0f, 20.0f);
    particles.set_signed_axis_attractors(false);
    particles.spawn(math::X_AXIS, math::X_AXIS, 17);
    particles.step(fake_canvas());
    HS_EXPECT_EQ(particles.pool[0].position, math::X_AXIS);
    HS_EXPECT_EQ(particles.pool[0].velocity, math::X_AXIS);
  };
  check.template operator()<false>();
  check.template operator()<true>();
}

/** @brief Divergence between generic and signed-axis particle paths. */
struct AxisDivergence {
  float position = 0,      ///< Worst position component error.
      velocity = 0,        ///< Worst velocity component error.
      norm = 0;            ///< Worst squared-norm error.
  double angle = 0;        ///< Worst angular separation.
  int seed_mismatches = 0; ///< Unequal color seeds.

  /** @brief Accumulates errors for a particle pair.
   * @param a Generic-path particle.
   * @param b Signed-axis particle. */
  void add(const auto &a, const auto &b) {
    seed_mismatches += a.color_seed != b.color_seed;
    position = hs_test::fold_worst(position,
                                   max_component_delta(a.position, b.position));
    velocity = hs_test::fold_worst(velocity,
                                   max_component_delta(a.velocity, b.velocity));
    angle =
        hs_test::fold_worst(angle, chord_angle_between(a.position, b.position));
    norm = hs_test::fold_worst(
        norm, std::abs(math::dot(a.position, a.position) - 1.0f));
    norm = hs_test::fold_worst(
        norm, std::abs(math::dot(b.position, b.position) - 1.0f));
  }

  /** @brief Checks accumulated errors against the equivalence bounds.
   * @param component_bound Maximum component error.
   * @param norm_bound Maximum squared-norm error. */
  void expect_within(float component_bound, float norm_bound) const {
    const double angle_bound = 2.0 * std::sqrt(3.0) * component_bound;
    HS_EXPECT_EQ(seed_mismatches, 0);
    HS_EXPECT_LE(position, component_bound);
    HS_EXPECT_LE(velocity, component_bound);
    HS_EXPECT_LE(angle, angle_bound);
    HS_EXPECT_LE(norm, norm_bound);
  }
};

/** @brief Bounds softened one-step signed-axis physics against the generic path. */
inline void test_particle_system_signed_axis_one_step_equivalence() {
  constexpr int COUNT = 256;
  static uint8_t reference_buf[128 * 1024];
  static uint8_t specialized_buf[128 * 1024];
  Arena reference_arena(reference_buf, sizeof(reference_buf));
  Arena specialized_arena(specialized_buf, sizeof(specialized_buf));
  AxisParticleSystem<COUNT, false> reference;
  AxisParticleSystem<COUNT, true> specialized;
  reference.init(reference_arena, 0.85f, 0.001f, 160.0f);
  specialized.init(specialized_arena, 0.85f, 0.001f, 160.0f);
  add_signed_axis_attractors(reference, 2.55f);
  add_signed_axis_attractors(specialized, 2.55f);
  constexpr float STRENGTHS[] = {0.35f, 1.1f, 2.55f, 0.8f, 3.2f, 1.7f};
  constexpr float SOFTENING_SQ[] = {0.0f,    0.0001f, 0.0004f,
                                    0.0009f, 0.0016f, 0.0036f};
  for (size_t i = 0; i < std::size(STRENGTHS); ++i) {
    reference.attractors[i].strength = STRENGTHS[i];
    specialized.attractors[i].strength = STRENGTHS[i];
    reference.attractors[i].softening_sq = SOFTENING_SQ[i];
    specialized.attractors[i].softening_sq = SOFTENING_SQ[i];
  }

  const hs_test::ScopedRng saved;
  hs::random().seed(0x61786973);
  for (int i = 0; i < COUNT; ++i) {
    const math::Vector pos = rand_unit();
    const float vel_x = hs::rand_f(-0.1f, 0.1f);
    const float vel_y = hs::rand_f(-0.1f, 0.1f);
    const float vel_z = hs::rand_f(-0.1f, 0.1f);
    math::Vector velocity(vel_x, vel_y, vel_z);
    reference.spawn(pos, velocity, static_cast<uint16_t>(i));
    specialized.spawn(pos, velocity, static_cast<uint16_t>(i));
  }

  reference.step(fake_canvas());
  specialized.step(fake_canvas());
  HS_EXPECT_EQ(reference.active(), COUNT);
  HS_EXPECT_EQ(reference.active(), specialized.active());
  AxisDivergence divergence;
  int life_mismatches = 0;
  for (size_t i = 0; i < reference.active(); ++i) {
    const auto &a = reference.pool[i];
    const auto &b = specialized.pool[i];
    life_mismatches += a.life != b.life;
    divergence.add(a, b);
  }
  std::printf("axis one-step particles=%u pos=%.9g vel=%.9g angle=%.9g "
              "norm=%.9g\n",
              reference.active(), divergence.position, divergence.velocity,
              divergence.angle, divergence.norm);
  constexpr float COMPONENT_BOUND = 2e-7f;
  HS_EXPECT_EQ(life_mismatches, 0);
  divergence.expect_within(COMPONENT_BOUND, 1e-6f);
}

/** @brief Pins signed-axis kill, horizon, and cross-axis fallback boundaries. */
inline void test_particle_system_signed_axis_boundaries() {
  auto compare = [](const math::Vector &position, const math::Vector &velocity,
                    float kill_radius, float event_horizon,
                    int expected_active) {
    uint8_t reference_buf[4096];
    uint8_t specialized_buf[4096];
    Arena reference_arena(reference_buf, sizeof(reference_buf));
    Arena specialized_arena(specialized_buf, sizeof(specialized_buf));
    AxisParticleSystem<1, false> reference;
    AxisParticleSystem<1, true> specialized;
    reference.init(reference_arena, 0.85f, 0.001f, 160.0f);
    specialized.init(specialized_arena, 0.85f, 0.001f, 160.0f);
    add_signed_axis_attractors(reference, 1.0f, kill_radius, event_horizon);
    add_signed_axis_attractors(specialized, 1.0f, kill_radius, event_horizon);
    reference.spawn(position, velocity, 1);
    specialized.spawn(position, velocity, 1);
    reference.step(fake_canvas());
    specialized.step(fake_canvas());
    HS_EXPECT_EQ(reference.active(), expected_active);
    HS_EXPECT_EQ(reference.active(), specialized.active());
    if (reference.active()) {
      HS_EXPECT_EQ(reference.pool[0].life, specialized.pool[0].life);
      HS_EXPECT_LE(max_component_delta(reference.pool[0].position,
                                       specialized.pool[0].position),
                   1e-5f);
      HS_EXPECT_LE(max_component_delta(reference.pool[0].velocity,
                                       specialized.pool[0].velocity),
                   1e-5f);
    }
  };
  auto at_chord_distance = [](float distance) {
    const float x = 1.0f - 0.5f * distance * distance;
    const float dx = x - 1.0f;
    return math::Vector(x, sqrtf(distance * distance - dx * dx), 0.0f);
  };
  auto boundary_positions = [](float radius) {
    return std::array<math::Vector, 3>{
        math::Vector(1.0f, std::nextafter(radius, 0.0f), 0.0f),
        math::Vector(1.0f, radius, 0.0f),
        math::Vector(
            1.0f,
            std::nextafter(radius, std::numeric_limits<float>::infinity()),
            0.0f)};
  };

  constexpr float KILL = 0.003f;
  constexpr float HORIZON = 0.2f;
  for (const math::Vector &axis :
       {math::X_AXIS, -math::X_AXIS, math::Y_AXIS, -math::Y_AXIS, math::Z_AXIS,
        -math::Z_AXIS}) {
    math::Vector tangent = math::cross(axis, math::X_AXIS);
    if (math::dot(tangent, tangent) < 0.5f)
      tangent = math::cross(axis, math::Y_AXIS);
    for (float radius : {KILL, HORIZON}) {
      const auto boundary = boundary_positions(radius);
      for (int side = 0; side < 3; ++side) {
        const auto &local = boundary[side];
        compare(axis * local.x + tangent * local.y, math::Vector(), KILL,
                HORIZON, radius == KILL && side == 0 ? 0 : 1);
      }
      for (float factor : {0.5f, 2.0f}) {
        const auto local = at_chord_distance(radius * factor);
        compare(axis * local.x + tangent * local.y, math::Vector(), KILL,
                HORIZON, radius == KILL && factor < 1.0f ? 0 : 1);
      }
    }
  }

  for (const math::Vector &position : {
           math::X_AXIS,
           math::Vector(1.0f, 1e-7f, 0.0f).normalized(),
           math::Vector(1.0f, 1e-5f, 0.0f).normalized(),
           -math::X_AXIS,
           math::Vector(-1.0f, 1e-7f, 0.0f).normalized(),
           math::Vector(-1.0f, 1e-5f, 0.0f).normalized(),
       })
    compare(position, math::Vector(), 0.0f, 0.0f, 1);
}

/** @brief Bounds deterministic multi-step signed-axis trajectory divergence. */
inline void test_particle_system_signed_axis_trajectory() {
  constexpr int COUNT = 32;
  constexpr int STEPS = 120;
  static uint8_t reference_buf[32 * 1024];
  static uint8_t specialized_buf[32 * 1024];
  Arena reference_arena(reference_buf, sizeof(reference_buf));
  Arena specialized_arena(specialized_buf, sizeof(specialized_buf));
  AxisParticleSystem<COUNT, false> reference;
  AxisParticleSystem<COUNT, true> specialized;
  reference.init(reference_arena, 0.85f, 0.001f, 160.0f);
  specialized.init(specialized_arena, 0.85f, 0.001f, 160.0f);
  add_signed_axis_attractors(reference, 2.55f);
  add_signed_axis_attractors(specialized, 2.55f);

  const math::Vector cube[] = {
      math::Vector(-1, -1, -1).normalized(),
      math::Vector(1, -1, -1).normalized(),
      math::Vector(1, 1, -1).normalized(),
      math::Vector(-1, 1, -1).normalized(),
      math::Vector(-1, -1, 1).normalized(),
      math::Vector(1, -1, 1).normalized(),
      math::Vector(1, 1, 1).normalized(),
      math::Vector(-1, 1, 1).normalized(),
  };
  for (int i = 0; i < COUNT; ++i) {
    const math::Vector pos = cube[i % 8];
    math::Vector velocity =
        math::cross(pos, i % 2 ? math::Y_AXIS : math::Z_AXIS).normalized();
    velocity *= 0.025f + 0.069f * static_cast<float>(i % 7) / 6.0f;
    reference.spawn(pos, velocity, static_cast<uint16_t>(i));
    specialized.spawn(pos, velocity, static_cast<uint16_t>(i));
  }

  AxisDivergence divergence;
  int active_mismatches = 0;
  size_t compared_particle_steps = 0;
  for (int step = 0; step < STEPS; ++step) {
    reference.step(fake_canvas());
    specialized.step(fake_canvas());
    active_mismatches += reference.active() != specialized.active();
    compared_particle_steps += reference.active();
    for (size_t i = 0; i < reference.active(); ++i) {
      const auto &a = reference.pool[i];
      const auto &b = specialized.pool[i];
      divergence.add(a, b);
    }
  }
  std::printf(
      "axis trajectory steps=%d particles=%u compared=%zu pos=%.9g vel=%.9g "
      "angle=%.9g norm=%.9g\n",
      STEPS, reference.active(), compared_particle_steps, divergence.position,
      divergence.velocity, divergence.angle, divergence.norm);
  HS_EXPECT_EQ(active_mismatches, 0);
  HS_EXPECT_GE(compared_particle_steps, size_t{2000});
  constexpr float COMPONENT_BOUND = 1e-5f;
  divergence.expect_within(COMPONENT_BOUND, 8e-6f);
}

/** @brief Point storage preserves directions, tangent motion, and lifetime. */
inline void test_point_particle_storage_and_lifetime() {
  for (int x = -1; x <= 1; ++x) {
    for (int y = -1; y <= 1; ++y) {
      for (int z = -1; z <= 1; ++z) {
        if (x == 0 && y == 0 && z == 0)
          continue;
        const math::Vector direction = math::Vector(x, y, z).normalized();
        Animation::PointParticle p;
        p.init(direction, {0.04f, 0.02f, -0.03f}, 1234, 800);
        const math::Vector decoded = p.get_position();
        HS_EXPECT_LE((decoded - direction).magnitude(), 5e-7f);
        HS_EXPECT_NEAR(decoded.magnitude(), 1.0f, 2e-7f);
        HS_EXPECT_NEAR(math::dot(decoded, p.velocity), 0.0f, 1e-8f);
        HS_EXPECT(std::isfinite(p.velocity.magnitude()), "velocity is finite");
        HS_EXPECT_EQ(p.history_length(), size_t{0});
        const auto copy = p;
        HS_EXPECT_EQ(copy.color_seed, 1234);
        HS_EXPECT_EQ(copy.life, 800);
        HS_EXPECT_NEAR((copy.get_position() - decoded).magnitude(), 0.0f, 0.0f);
      }
    }
  }
  for (const math::Vector source :
       {math::Vector(1.0f, 0.3f, 1e-7f), math::Vector(1.0f, 0.3f, -1e-7f),
        math::Vector(-0.3f, -1.0f, 1e-7f), math::Vector(-0.3f, -1.0f, -1e-7f),
        math::Vector(1e-7f, -1e-7f, -1.0f),
        math::Vector(-1e-7f, 1e-7f, -1.0f)}) {
    const math::Vector direction = source.normalized();
    Animation::PointParticle p;
    p.init(direction, {0.04f, 0.02f, -0.03f}, 0, 800);
    const math::Vector decoded = p.get_position();
    HS_EXPECT_LE((decoded - direction).magnitude(), 5e-7f);
    HS_EXPECT_NEAR(decoded.magnitude(), 1.0f, 2e-7f);
    HS_EXPECT_NEAR(math::dot(decoded, p.velocity), 0.0f, 1e-8f);
  }

  static uint8_t storage[4096];
  Arena arena(storage, sizeof(storage));
  Animation::ParticleSystem<288, 2, 0, 1, 1, false, 1, Animation::PointParticle>
      ps;
  ps.init(arena, 1.0f, 0.0f, 3.0f);
  ps.spawn(math::X_AXIS, {0.0f, 0.01f, 0.0f}, 17);
  ps.spawn(math::Y_AXIS, {0.0f, 0.0f, 0.01f}, 29);
  ps.pool[0].life = 1;
  ps.step(fake_canvas());
  HS_EXPECT_EQ(ps.active(), 1);
  HS_EXPECT_EQ(ps.pool[0].color_seed, 29);
  HS_EXPECT_EQ(ps.pool[0].life, 2);
  HS_EXPECT_GT(ps.pool[0].get_position().z, 0.005f);
  HS_EXPECT_NEAR(ps.pool[0].get_position().magnitude(), 1.0f, 2e-7f);
  HS_EXPECT_NEAR(math::dot(ps.pool[0].get_position(), ps.pool[0].velocity),
                 0.0f, 1e-8f);
  ps.step(fake_canvas());
  HS_EXPECT_EQ(ps.active(), 1);
  ps.step(fake_canvas());
  HS_EXPECT_EQ(ps.active(), 0);
}

/** @brief A point particle's last step turns back to where it started, with
 *         and without its angle capped. */
inline void test_point_particle_step_start_recovers_previous_position() {
  const auto boundary = Animation::particle_step_start(
      math::Vector(1.0f, 0.0f, 0.0f), math::Vector(0.0f, 0.5f, 0.0f), 0.5f);
  HS_EXPECT_NEAR(boundary.x, cosf(0.5f), 3e-7f);
  HS_EXPECT_NEAR(boundary.y, -sinf(0.5f), 3e-7f);
  HS_EXPECT_EQ(boundary.z, 0.0f);
  constexpr int COUNT = 64;
  static uint8_t storage[64 * 1024];
  Arena arena(storage, sizeof(storage));
  Animation::ParticleSystem<288, COUNT, 0, 1, 6, true, 1,
                            Animation::PointParticle>
      ps;
  ps.init(arena, 0.99965f, 0.001f, 800.0f);
  add_signed_axis_attractors(ps, 0.1f, 0.008f, 0.0f);
  hs::Pcg32 state(3u);
  for (int i = 0; i < COUNT; ++i) {
    const float px = rand_uniform(state, -1.0f, 1.0f);
    const float py = rand_uniform(state, -1.0f, 1.0f);
    const float pz = rand_uniform(state, -1.0f, 1.0f);
    const math::Vector p = math::Vector(px, py, pz).normalized();
    const float vx = rand_uniform(state, -1.0f, 1.0f);
    const float vy = rand_uniform(state, -1.0f, 1.0f);
    const float vz = rand_uniform(state, -1.0f, 1.0f);
    const float speed = rand_uniform(state, 0.005f, 0.05f);
    const math::Vector v = math::Vector(vx, vy, vz) * speed;
    ps.spawn(p, v, uint16_t(i));
  }
  std::array<math::Vector, COUNT> before{};
  std::array<uint16_t, COUNT> seed{};
  int checked = 0, capped = 0;
  float worst = 0.0f;
  for (float cap : {0.04f, 0.01f}) {
    ps.motion_cap = cap;
    for (int frame = 0; frame < 4; ++frame) {
      for (int i = 0; i < ps.active(); ++i) {
        before[i] = ps.pool[i].get_position();
        seed[i] = ps.pool[i].color_seed;
      }
      ps.step(fake_canvas());
      for (int i = 0; i < ps.active(); ++i) {
        const auto &p = ps.pool[i];
        if (p.color_seed != seed[i])
          continue;
        const math::Vector start =
            Animation::particle_step_start(p.get_position(), p.velocity, cap);
        worst = fold_worst(worst, (start - before[i]).magnitude());
        capped += p.velocity.magnitude() > cap;
        ++checked;
      }
    }
  }
  HS_EXPECT_GT(checked, 400);
  HS_EXPECT_GT(capped, 50);
  HS_EXPECT_LE(worst, 2e-6f);
}

/**
 * @brief Verifies a registered emitter runs on every ParticleSystem::step and
 * can spawn into the pool.
 */
inline void test_particle_system_emitter_dispatch() {
  static uint8_t buf[256 * 1024];
  Arena arena(buf, sizeof(buf));
  Animation::ParticleSystem<32, 4> ps;
  ps.init(arena);
  int calls = 0;
  ps.add_emitter([&](Animation::ParticleSystem<32, 4> &sys) {
    calls++;
    sys.spawn(math::Vector(1, 0, 0), math::Vector(0, 0, 0), 0);
  });
  ps.step(fake_canvas());
  HS_EXPECT_EQ(calls, 1);
  HS_EXPECT_GT(static_cast<int>(ps.active()), 0);
  ps.step(fake_canvas());
  HS_EXPECT_EQ(calls, 2); // runs every frame
}

} // namespace hs_test::animation_tests
