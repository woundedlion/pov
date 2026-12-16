/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Spherical sensor geometry and chemotactic turning.
 */

#include "core/animation/chemotaxis.h"
#include "tests/test_harness.h"
#include "tests/vec_test_util.h"
#include <array>
#include <cmath>

namespace hs_test::animation_tests {

/** @brief Checks forward projection and symmetric flanks at the north pole. */
inline void test_chemotaxis_sensor_fan() {
  const Animation::Chemotaxis STEERING({.distance = atanf(.25f),
                                        .angle = math::PI_F * .25f,
                                        .turn = .35f,
                                        .escape = .8f,
                                        .jitter = 0,
                                        .crowding = 1,
                                        .crowded_jitter = 0});
  std::array<math::Vector, 3> samples{};
  size_t count = 0;
  auto field = [&](const math::Vector &p) {
    if (count < samples.size())
      samples[count] = p;
    ++count;
    return -p.z;
  };
  const auto HEADING = STEERING.heading(math::Y_AXIS, math::X_AXIS * .017f,
                                        field, [] { return 0.f; });
  HS_EXPECT_EQ(count, 3u);
  HS_EXPECT_VEC(samples[0], math::Vector(1, 4, 0) / sqrtf(17), 1e-6f);
  HS_EXPECT_VEC(samples[1], math::Vector(1, 4, -1) / sqrtf(18), 1e-6f);
  HS_EXPECT_VEC(samples[2], math::Vector(1, 4, 1) / sqrtf(18), 1e-6f);
  HS_EXPECT_VEC(HEADING, math::Vector(cosf(.35f), 0, -sinf(.35f)), 1e-6f);
  const auto STRAIGHT = STEERING.heading(
      math::Y_AXIS, math::X_AXIS, [](const math::Vector &) { return 0; },
      [] { return 1.f; });
  HS_EXPECT_VEC(STRAIGHT, math::X_AXIS, 0.f);
}

/** @brief Verifies tie, flank, trough and crowding responses with signed draws. */
inline void test_chemotaxis_turns() {
  const Animation::Chemotaxis STEERING({.distance = .15f,
                                        .angle = .5f,
                                        .turn = .4f,
                                        .escape = .9f,
                                        .jitter = .2f,
                                        .crowding = 6,
                                        .crowded_jitter = .8f});
  auto check = [&](float center, float left, float right, float yaw,
                   int draws) {
    int count = 0;
    auto field = [&](const math::Vector &p) {
      return p.y > 0 ? left : p.y < 0 ? right : center;
    };
    auto noise = [&] { return ++count == 1 ? -.5f : .25f; };
    const auto HEADING =
        STEERING.heading(math::Z_AXIS, math::X_AXIS * 3, field, noise);
    HS_EXPECT_EQ(count, draws);
    HS_EXPECT_VEC(HEADING, math::Vector(cosf(yaw), sinf(yaw), 0), 1e-6f);
  };
  check(6, 6, 6, -.1f, 1);
  check(7, 7, 2, -.4f, 1);
  check(4, 3, 7, -.5f, 1);
  check(4, 8, 6, -.4f, 2);
  check(7, 8, 9, -.25f, 2);
}

} // namespace hs_test::animation_tests
