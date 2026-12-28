/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Orientation sampling and history contracts. */

#include "core/animation/animation.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

namespace hs_test::animation_tests {

/** @brief Whether get accepts the index type.
 * @tparam Index Candidate index type. */
template <typename Index>
concept OrientationGetIndex = requires(const math::Orientation<> &orientation,
                                       Index index) { orientation.get(index); };
/** @brief Whether orient accepts the index type.
 * @tparam Index Candidate index type. */
template <typename Index>
concept OrientationOrientIndex =
    requires(const math::Orientation<> &orientation, const math::Vector &point,
             Index index) { orientation.orient(point, index); };
/** @brief Whether unorient accepts the index type.
 * @tparam Index Candidate index type. */
template <typename Index>
concept OrientationUnorientIndex =
    requires(const math::Orientation<> &orientation, const math::Vector &point,
             Index index) { orientation.unorient(point, index); };
static_assert(OrientationGetIndex<int> && !OrientationGetIndex<float>);
static_assert(OrientationOrientIndex<int> && !OrientationOrientIndex<float>);
static_assert(OrientationUnorientIndex<int> &&
              !OrientationUnorientIndex<float>);

/** @brief Upsampling interpolates both arcs of an uneven three-key history. */
inline void test_orientation_upsample_unequal_arcs() {
  math::Orientation<8> o;
  o.push(math::make_rotation(math::Z_AXIS, 0.2f));
  o.push(math::make_rotation(math::Z_AXIS, 1.0f));

  constexpr float ANGLES[] = {0.0f, 0.1f, 0.2f, 0.6f, 1.0f};
  o.upsample(5);
  HS_EXPECT_EQ(o.length(), 5);
  for (int i = 0; i < 5; ++i) {
    const auto expected = math::make_rotation(math::Z_AXIS, ANGLES[i]);
    HS_EXPECT_NEAR(std::abs(math::dot(o.get(i), expected)), 1.0f, 1e-5f);
  }
}

/**
 * @brief `Orientation::sample(float)` hits every history frame at its fraction,
 *        slerps between them, and returns the lone frame of a still history.
 */
inline void test_orientation_sample_follows_history() {
  math::Orientation<> o(math::make_rotation(math::Y_AXIS, 0.25f));
  o.push(math::make_rotation(math::Y_AXIS, 0.35f));
  o.push(math::make_rotation(math::Y_AXIS, 0.75f));
  for (int i = 0; i < o.length(); ++i)
    HS_EXPECT_NEAR(std::fabs(math::dot(o.sample(0.5f * i), o.get(i))), 1.0f,
                   1e-5f);
  const math::Quaternion mid = o.sample(0.75f);
  const math::Quaternion want = math::make_rotation(math::Y_AXIS, 0.55f);
  HS_EXPECT_NEAR(std::fabs(math::dot(mid, want)), 1.0f, 1e-5f);
  const math::Quaternion early = o.sample(0.25f);
  const math::Quaternion early_want = math::make_rotation(math::Y_AXIS, 0.30f);
  HS_EXPECT_NEAR(std::fabs(math::dot(early, early_want)), 1.0f, 1e-5f);

  const math::Orientation<> still(math::make_rotation(math::X_AXIS, 0.3f));
  HS_EXPECT_NEAR(std::fabs(math::dot(still.sample(0.4f), still.get())), 1.0f,
                 1e-6f);
}

} // namespace hs_test::animation_tests
