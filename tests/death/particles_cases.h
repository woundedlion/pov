/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Death cases for particle storage and motion guards. */

#include "core/animation/chemotaxis.h"
#include "tests/death/context.h"
#include "tests/death/fixtures.h"

namespace hs_test::death_tests {

/** @brief A side sensor must point into the forward hemisphere. */
inline void case_chemotaxis_sensor_angle() {
  Animation::Chemotaxis::Params sensors{};
  sensors.angle = 1.f;
  (void)Animation::Chemotaxis(sensors);
  death_admitted();
  sensors.angle = opaque(math::PI_F * .5f);
  (void)Animation::Chemotaxis(sensors);
}

/**
 * @brief Initializes a particle system on a static arena.
 * @param friction Friction passed to ParticleSystem::init.
 * @param gravity Gravity passed to ParticleSystem::init.
 * @param max_life Maximum lifetime passed to ParticleSystem::init.
 */
inline void init_particle_system(float friction, float gravity,
                                 float max_life) {
  static uint8_t buf[4096];
  Arena arena(buf, sizeof(buf));
  Animation::ParticleSystem<32, 1> ps;
  ps.init(arena, friction, gravity, max_life);
}

/** @brief Pipeline stub for the particle-render lifetime death case. */
struct DeathPlotPipeline {
  /** @brief Accepts a spherical particle sample. */
  void plot(Canvas &, const math::Vector &, const Pixel &, float, float) {}
  /** @brief Accepts a screen-space particle sample. */
  void plot(Canvas &, float, float, const Pixel &, float, float) {}
};

/** @brief An emitter enabling paired physics must supply all six attractors. */
inline void case_particle_emitter_incomplete_axes() {
  static uint8_t storage[4096];
  Arena arena(storage, sizeof(storage));
  Animation::ParticleSystem<32, 1, 1, 1, 6, true> ps;
  ps.init(arena);
  ps.set_signed_axis_attractors(false);
  ps.add_emitter([](auto &system) {
    system.set_signed_axis_attractors(true);
    system.spawn(math::X_AXIS, {}, 0);
    death_admitted();
  });
  hs_test::StubEffect effect(8, 8);
  Canvas canvas(effect);
  ps.step(canvas);
}

/** @brief Enabling signed-axis physics validates registered positions. */
inline void case_particle_enable_signed_axis_invalid_positions() {
  static uint8_t storage[4096];
  Arena arena(storage, sizeof(storage));
  Animation::ParticleSystem<32, 1, 1, 1, 6, true> ps;
  ps.init(arena);
  ps.set_signed_axis_attractors(false);
  for (const math::Vector &axis : {math::X_AXIS, -math::X_AXIS, math::Y_AXIS,
                                   -math::Y_AXIS, math::Z_AXIS, -math::Z_AXIS})
    ps.add_attractor(axis, 1.0f, 0.01f, 0.1f);
  ps.set_signed_axis_attractors(true);
  death_admitted();
  ps.set_signed_axis_attractors(false);
  ps.attractors[0].position = math::Y_AXIS;
  ps.set_signed_axis_attractors(true);
}

/** @brief Signed-axis registration rejects positions even slightly off-axis. */
inline void case_particle_add_non_axis_attractor() {
  static uint8_t storage[4096];
  Arena arena(storage, sizeof(storage));
  Animation::ParticleSystem<32, 1, 1, 1, 6, true> ps;
  ps.init(arena);
  ps.add_attractor(math::X_AXIS, 1.0f, 0.01f, 0.1f);
  death_admitted();
  const math::Vector offset(-1.0f, 0.5f * math::TOLERANCE, 0.0f);
  ps.add_attractor(offset, 1.0f, 0.01f, 0.1f);
}

/** @brief Death case: a zero particle lifetime must trap. */
inline void case_particle_lifetime_zero() {
  init_particle_system(0.85f, 0.0f, opaque(0.0f));
}

/** @brief Particle initialization rejects NaN friction. */
inline void case_particle_friction_nan() {
  init_particle_system(opaque(std::numeric_limits<float>::quiet_NaN()), 0.001f,
                       600.0f);
}

/** @brief Particle initialization rejects NaN gravity. */
inline void case_particle_gravity_nan() {
  init_particle_system(0.85f, opaque(std::numeric_limits<float>::quiet_NaN()),
                       600.0f);
}

/** @brief Death case: a negative attractor softening radius must trap. */
inline void case_particle_attractor_softening_negative() {
  static uint8_t buf[4096];
  Arena arena(buf, sizeof(buf));
  Animation::ParticleSystem<32, 1> ps;
  ps.init(arena);
  ps.add_attractor(math::X_AXIS, 1.0f, 0.01f, 0.1f, opaque(-1.0f));
}

/** @brief Death case: a NaN particle lifetime must trap. */
inline void case_particle_lifetime_nan() {
  init_particle_system(0.85f, 0.0f,
                       opaque(std::numeric_limits<float>::quiet_NaN()));
}

/** @brief Death case: a particle lifetime above uint16_t must trap. */
inline void case_particle_lifetime_over_max() {
  init_particle_system(0.85f, 0.0f, opaque(65536.0f));
}

/** @brief Death case: a nonempty render with zero max_life must trap. */
inline void case_particle_render_zero_lifetime() {
  configure_arenas_default();
  static uint8_t buf[4096];
  Arena arena(buf, sizeof(buf));
  Animation::ParticleSystem<32, 1> ps;
  ps.init(arena, 0.85f, 0.0f, 1.0f);
  ps.spawn(math::Vector(1, 0, 0), math::Vector(), 0);
  ps.max_life = 0;

  DeathEffect fx;
  Canvas canvas(fx);
  DeathPlotPipeline pipeline;
  Plot::ParticleSystem::draw<32, 16>(pipeline, canvas, ps,
                                     [](const math::Vector &, Fragment &) {});
}

} // namespace hs_test::death_tests
