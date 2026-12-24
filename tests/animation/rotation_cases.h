/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Rotation subdivision, frame deltas and local/world motion composition.
 */
#pragma once

#include "core/animation/animation.h"
#include "tests/test_fixture.h"
#include "tests/vec_test_util.h"
#include "tests/test_harness.h"
#include "tests/animation/canvas_fixture.h"
#include <limits>

namespace hs_test::animation_tests {

// Rotation subdivision and accumulated frame deltas.

/**
 * @brief Verifies rotation_substeps returns a tight ceil with each sub-interval
 * within MAX.
 */
inline void test_rotation_substeps_shared_and_tight() {
  constexpr float MAX = 0.1f;
  // Always at least 1, even for a sub-threshold angle.
  HS_EXPECT_EQ(Animation::rotation_substeps(0.0f, MAX), 1);
  HS_EXPECT_EQ(Animation::rotation_substeps(MAX * 0.5f, MAX), 1);
  // Tight ceil: N*MAX needs exactly N subdivisions.
  HS_EXPECT_EQ(Animation::rotation_substeps(MAX, MAX), 1);
  HS_EXPECT_EQ(Animation::rotation_substeps(MAX * 3.0f, MAX), 3);
  HS_EXPECT_EQ(Animation::rotation_substeps(MAX * 3.2f, MAX), 4);
  // NaN yields 1; infinite or huge sweeps clamp to ROTATION_MAX_SUBSTEPS.
  HS_EXPECT_EQ(Animation::rotation_substeps(
                   std::numeric_limits<float>::quiet_NaN(), MAX),
               1);
  HS_EXPECT_EQ(
      Animation::rotation_substeps(std::numeric_limits<float>::infinity(), MAX),
      Animation::ROTATION_MAX_SUBSTEPS);
  HS_EXPECT_EQ(Animation::rotation_substeps(MAX * 1e6f, MAX),
               Animation::ROTATION_MAX_SUBSTEPS);
  // Every sub-interval stays within MAX.
  for (float a = 0.0f; a < 2.0f; a += 0.013f) {
    int n = Animation::rotation_substeps(a, MAX);
    HS_EXPECT_GE(n, 1);
    HS_EXPECT_LE(a / n, MAX + 1e-6f);
  }
}

/**
 * @brief Verifies Rotation::step does not discard sub-MIN_STEP_ANGLE increments.
 */
inline void test_rotation_accumulates_subthreshold_deltas() {
  using Ori = math::Orientation<16>;
  Ori o; // identity
  // Every frame's raw delta is below MIN_STEP_ANGLE.
  Animation::Rotation<288, 16> rot(o, math::Z_AXIS, 0.05f, 1000,
                                   math::ease_linear);
  for (int i = 0; i < 20; ++i)
    rot.step(fake_canvas());
  // A Z rotation sends +X toward +Y.
  math::Vector v = o.orient(math::X_AXIS, o.length() - 1);
  HS_EXPECT_NEAR(v.y, sinf(0.001f), 1.1e-4f);
  HS_EXPECT_NEAR(v.x, 1.0f, 1e-3f);
}

/**
 * @brief Verifies a Rotation rewound each cycle lands its full sweep every cycle.
 * @details An easing with zero slope at t=1 leaves a sub-MIN_STEP_ANGLE residual on
 * the final frame, which has no successor to accumulate into.
 */
inline void test_rotation_applies_final_frame_residual() {
  using Ori = math::Orientation<16>;
  constexpr float ANGLE = 0.2f;
  constexpr int DURATION = 1000;
  constexpr int CYCLES = 10;
  Ori o; // identity
  Animation::Rotation<288, 16> rot(o, math::Z_AXIS, ANGLE, DURATION,
                                   math::ease_in_out_sin);
  for (int c = 0; c < CYCLES; ++c) {
    for (int i = 0; i < DURATION; ++i)
      rot.step(fake_canvas());
    rot.rewind();
  }
  // A Z rotation sends +X to (cos, sin) of the accumulated angle.
  math::Vector v = o.orient(math::X_AXIS, o.length() - 1);
  HS_EXPECT_NEAR(std::atan2(v.y, v.x), ANGLE * CYCLES, 2e-4f);
}

/** @brief A quadratic easing curve sets the angle at each rotation step. */
inline void test_rotation_applies_easing() {
  using Ori = math::Orientation<16>;
  constexpr float ANGLE = 1.2f;
  constexpr int DURATION = 4;
  Ori o; // identity
  Animation::Rotation<288, 16> rot(o, math::Z_AXIS, ANGLE, DURATION,
                                   [](float t) { return t * t; });
  for (int step = 1; step <= DURATION; ++step) {
    rot.step(fake_canvas());
    const float t = static_cast<float>(step) / DURATION;
    const math::Vector v = o.orient(math::X_AXIS, o.length() - 1);
    HS_EXPECT_NEAR(std::atan2(v.y, v.x), ANGLE * t * t, 2e-4f);
  }
}

/** @brief Local and world rotations compose on opposite sides of a nonidentity start. */
inline void test_rotation_and_motion_local_world_composition() {
  const auto start = math::make_rotation(math::X_AXIS, math::PI_F * 0.5f);
  constexpr float ANGLE = 0.3f;
  const auto delta = math::make_rotation(math::Z_AXIS, ANGLE);
  const auto local = start * delta;
  const auto world = delta * start;
  HS_EXPECT_GT((local.v - world.v).length(), 0.1f);
  for (const auto space : {Animation::Space::Local, Animation::Space::World}) {
    math::Orientation<16> rotation(start);
    Animation::Rotation<288, 16>::animate(fake_canvas(), rotation, math::Z_AXIS,
                                          ANGLE, math::ease_linear, space);
    HS_EXPECT_QUAT(rotation.get(rotation.length() - 1),
                   space == Animation::Space::Local ? local : world, 1e-5f);
    ProceduralPath path;
    path.f = [](float t) {
      return math::Vector(cosf(ANGLE * t), sinf(ANGLE * t), 0.0f);
    };
    math::Orientation<16> motion_orientation(start);
    Animation::Motion<288, 16> motion(motion_orientation, path, 1,
                                      {.space = space});
    motion.step(fake_canvas());
    HS_EXPECT_QUAT(motion_orientation.get(motion_orientation.length() - 1),
                   space == Animation::Space::Local ? local : world, 1e-5f);
  }
}

} // namespace hs_test::animation_tests
