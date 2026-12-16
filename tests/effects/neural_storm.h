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

namespace hs_test::effects_tests {
/** @brief Probes the coupled simulation at frame boundaries. */
struct NeuralStormWhiteBox {
  /** @brief New trails conduct a pulse that accelerates walkers on the next frame. */
  static void test_pulse_transport() {
    NeuralStorm<DEFAULT_W, DEFAULT_H> fx;
    fx.init();
    fx.params.spark_rate = 0;
    fx.draw_frame();
    fx.advance_display();
    HS_EXPECT_EQ(fx.particles.active(), 1536);
    uint32_t total = 0;
    for (int i = 0; i < ReactionGraph::RD_N; ++i)
      total += fx.field.density(i);
    HS_EXPECT_EQ(total, 1536u * 1024);
    const auto &walker = fx.particles.pool[0];
    const auto START = walker.position;
    const int SOURCE = fx.nodes.lookup(START);
    HS_EXPECT_GE(fx.field.density(SOURCE), 1024);
    HS_EXPECT_NEAR(walker.velocity.magnitude(), .021f, 1e-6f);
    fx.field.step({0, 0}, {6, 24}, 0,
                  [SOURCE](int node) { return node == SOURCE; });
    fx.draw_frame();
    fx.advance_display();
    HS_EXPECT_NEAR(walker.velocity.magnitude(), .021f + .9f * .026f, 1e-6f);
    HS_EXPECT_NEAR(math::dot(START, walker.position), cosf(.0444f), 2e-6f);
    HS_EXPECT_NEAR(math::dot(walker.velocity, walker.position), 0.f, 1e-6f);
    HS_EXPECT_NEAR(ReactionGraph::Excitation::pulse(
                       static_cast<uint8_t>(walker.color_seed)),
                   .9f, 1e-6f);
  }

  /** @brief Population edits preserve surviving paths and the shared field. */
  static void test_population() {
    NeuralStorm<DEFAULT_W, DEFAULT_H> fx;
    fx.init();
    auto snapshot = fx.serialize_parameters();
    for (int count : {2048, 256, 2048}) {
      snapshot.params.population = static_cast<float>(count);
      HS_EXPECT_TRUE(fx.restore_parameters(snapshot));
      fx.draw_frame();
      fx.advance_display();
      HS_EXPECT_EQ(fx.particles.active(), count);
      HS_EXPECT_EQ(fx.particles.dropped_spawns(), 0u);
    }
    HS_EXPECT_EQ(fx.particles.pool[0].history_length(), size_t(4));
    HS_EXPECT_EQ(fx.particles.pool[256].history_length(), size_t(2));
    uint32_t total = 0;
    for (int i = 0; i < ReactionGraph::RD_N; ++i)
      total += fx.field.density(i);
    HS_EXPECT_GT(total, 2048u * 1024);
  }
};
} // namespace hs_test::effects_tests
