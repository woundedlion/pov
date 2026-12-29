/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file neural_storm.h
 * @brief Neural Storm field, walker and emission coupling.
 */

#include "effects/NeuralStorm.h"
#include "tests/effects/fixture.h"

#include <algorithm>
#include <initializer_list>

namespace hs_test::effects_tests {

/** @brief Exposes walker, pulse, and appearance folders in panel order. */
inline void test_neural_storm_parameter_groups() {
  NeuralStorm<DEFAULT_W, DEFAULT_H> fx;
  fx.init();
  const auto &parameters = fx.getParameters();
  auto expect_group = [&](const ParameterGroup &group,
                          std::initializer_list<const char *> names) {
    for (const char *name : names) {
      HS_CONTEXT(name);
      const auto *parameter = parameters.find(name);
      HS_EXPECT_TRUE(parameter && parameter->group);
      if (parameter && parameter->group) {
        HS_EXPECT_STREQ(parameter->group->name, group.name);
        HS_EXPECT_STREQ(parameter->group->title, group.title);
        HS_EXPECT_EQ(parameter->group->order, group.order);
      }
    }
  };
  HS_EXPECT_EQ(parameters.size(), size_t{16});
  expect_group({"walkers-and-trails", "Walkers & Trails", 0},
               {"Population", "Sensor Distance", "Sensor Angle", "Turn",
                "Exploration", "Speed", "Diffusion", "Evaporation"});
  expect_group({"sparks-and-pulses", "Sparks & Pulses", 1},
               {"Threshold", "Spark Rate", "Refractory", "Surge"});
  expect_group({"appearance", "Appearance", 2},
               {"Hue", "Brightness", "Noise Frequency", "Noise Strength"});
}

/** @brief Probes the coupled simulation at frame boundaries. */
struct NeuralStormWhiteBox {
  /** @param walker Walker whose trail to inspect.
   * @return Number of valid positions including the tip. */
  static size_t
  history_length(const NeuralStorm<DEFAULT_W, DEFAULT_H>::Walker &walker) {
    const auto &trail = walker.trail;
    const auto end = std::find_if(trail.begin(), trail.end(), walker.missing);
    return static_cast<size_t>(end - trail.begin()) + 1;
  }

  /** @brief New trails conduct a pulse that accelerates walkers on the next frame. */
  static void test_pulse_transport() {
    NeuralStorm<DEFAULT_W, DEFAULT_H> fx;
    fx.init();
    const int POPULATION = static_cast<int>(fx.params.population + .5f);
    fx.params.spark_rate = 0;
    fx.draw_frame();
    fx.advance_display();
    HS_EXPECT_EQ(fx.particles.active(), POPULATION);
    uint32_t total = 0;
    for (int i = 0; i < ReactionGraph::RD_N; ++i)
      total += fx.field.density(i);
    HS_EXPECT_EQ(total, static_cast<uint32_t>(POPULATION) * fx.DEPOSIT);
    const auto &walker = fx.particles.pool[0];
    const auto START = walker.position;
    const auto VIEW = fx.orientation.orient(math::Y_AXIS);
    const unsigned TINT_SEED = walker.color_seed & 0xff00u;
    const auto first = fx.particles.pool.begin();
    HS_EXPECT_TRUE(std::any_of(first, first + fx.particles.active(),
                               [TINT_SEED](const auto &p) {
                                 return (p.color_seed & 0xff00u) != TINT_SEED;
                               }));
    const int SOURCE = fx.nodes.lookup(START);
    HS_EXPECT_GE(fx.field.density(SOURCE), fx.DEPOSIT);
    HS_EXPECT_NEAR(walker.velocity.magnitude(), fx.params.speed, 1e-6f);
    fx.field.step({0, 0}, {6, 24}, 0,
                  [SOURCE](int node) { return node == SOURCE; });
    fx.draw_frame();
    fx.advance_display();
    HS_EXPECT_LT(math::dot(VIEW, fx.orientation.orient(math::Y_AXIS)), .9999f);
    HS_EXPECT_EQ(walker.color_seed & 0xff00u, TINT_SEED);
    const float ARC = fx.params.speed + .9f * fx.params.surge;
    HS_EXPECT_NEAR(walker.velocity.magnitude(), ARC, 1e-6f);
    HS_EXPECT_NEAR(math::dot(START, walker.position), cosf(ARC), 2e-6f);
    HS_EXPECT_NEAR(math::dot(walker.velocity, walker.position), 0.f, 1e-6f);
    HS_EXPECT_NEAR(ReactionGraph::Excitation::pulse(
                       static_cast<uint8_t>(walker.color_seed)),
                   .9f, 1e-6f);
  }

  /** @brief Each preset fits the registered parameter ranges. */
  static void test_presets_in_range() {
    NeuralStorm<DEFAULT_W, DEFAULT_H> fx;
    fx.init();
    for (size_t i = 0; i < fx.PRESET_IDS.size(); ++i) {
      HS_CONTEXT("preset", static_cast<int>(i));
      HS_EXPECT_TRUE(fx.synchronizePreset(i));
      hs_test::expect_params_in_range(fx, "preset");
    }
  }

  /** @brief Population edits preserve paths within slider and device arena limits. */
  static void test_population() {
    constexpr int MAX_POPULATION = neural_storm::CAPACITY;
    NeuralStorm<DEFAULT_W, DEFAULT_H> fx;
    fx.init();
    const auto *population = fx.getParameters().find("Population");
    HS_EXPECT_TRUE(population);
    if (population)
      HS_EXPECT_EQ(population->max, static_cast<float>(MAX_POPULATION));
    HS_EXPECT_TRUE(fx.synchronizePreset(0));
    auto snapshot = fx.serialize_parameters();
    snapshot.params.population = MAX_POPULATION + 1;
    HS_EXPECT_FALSE(fx.restore_parameters(snapshot));
    for (int count : {MAX_POPULATION, 256, MAX_POPULATION}) {
      snapshot.params.population = static_cast<float>(count);
      HS_EXPECT_TRUE(fx.restore_parameters(snapshot));
      fx.draw_frame();
      fx.advance_display();
      HS_EXPECT_EQ(fx.particles.active(), count);
      HS_EXPECT_EQ(fx.particles.dropped_spawns(), 0u);
    }
    HS_EXPECT_EQ(history_length(fx.particles.pool[0]), size_t(4));
    HS_EXPECT_EQ(history_length(fx.particles.pool[256]), size_t(2));
    uint32_t total = 0;
    for (int i = 0; i < ReactionGraph::RD_N; ++i)
      total += fx.field.density(i);
    HS_EXPECT_GT(total, static_cast<uint32_t>(MAX_POPULATION) * fx.DEPOSIT);
    for (int i = 0; i < 8; ++i) {
      const auto START = fx.particles.pool[0].position;
      fx.draw_frame();
      fx.advance_display();
      const auto &walker = fx.particles.pool[0];
      const auto EXPECTED = math::Snorm3::encode(START);
      HS_EXPECT_EQ(walker.trail.front().x, EXPECTED.x);
      HS_EXPECT_EQ(walker.trail.front().y, EXPECTED.y);
      HS_EXPECT_EQ(walker.trail.front().z, EXPECTED.z);
      HS_EXPECT_EQ(history_length(walker), size_t(std::min(i + 5, fx.HISTORY)));
    }
    HS_EXPECT_LE(persistent_arena.get_high_water_mark() +
                     scratch_arena_a.get_capacity() +
                     scratch_arena_b.get_capacity(),
                 DEVICE_GLOBAL_ARENA_SIZE);
  }

  /** @brief Exposes independent frequency and strength controls for trail tint. */
  static void test_noise_controls() {
    NeuralStorm<DEFAULT_W, DEFAULT_H> fx;
    fx.init();
    HS_EXPECT_EQ(fx.updateParameter("Noise Frequency", 56.0f),
                 ParamSetResult::APPLIED);
    HS_EXPECT_EQ(fx.updateParameter("Noise Strength", 0.0f),
                 ParamSetResult::APPLIED);
    HS_EXPECT_EQ(fx.params.noise_frequency, 56.0f);
    HS_EXPECT_EQ(fx.params.noise_strength, 0.0f);
  }

  /** @brief Noise gives otherwise identical resting strands distinct hues. */
  static void test_strand_hue() {
    const auto emission = [](uint16_t seed, float frequency, float strength) {
      reset_globals();
      NeuralStorm<DEFAULT_W, DEFAULT_H> fx;
      fx.init();
      fx.params.noise_frequency = frequency;
      fx.params.noise_strength = strength;
      fx.particles.spawn(math::X_AXIS, math::Z_AXIS * .021f, seed << 8);
      auto &walker = fx.particles.pool[0];
      walker.record_start();
      walker.position = math::Vector(cosf(.021f), 0, sinf(.021f));
      {
        Canvas canvas(fx);
        fx.render(canvas);
      }
      fx.advance_display();
      return frame_channel_totals(fx);
    };
    const auto cool = emission(0, 32.f, .5f);
    const auto warm = emission(48, 32.f, .5f);
    const auto neutral = emission(0, 32.f, 0.f);
    HS_EXPECT_TRUE(neutral[0] || neutral[1] || neutral[2]);
    HS_EXPECT_TRUE(cool != neutral);
    HS_EXPECT_TRUE(warm != neutral);
    HS_EXPECT_TRUE(cool != warm);
    HS_EXPECT_TRUE(warm != emission(96, 32.f, .5f));
    HS_EXPECT_TRUE(warm == emission(96, 16.f, .5f));
    HS_EXPECT_TRUE(neutral == emission(48, 32.f, 0.f));
  }
};
} // namespace hs_test::effects_tests
