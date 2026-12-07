/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Plot::DistortedRing sampling tests.
 */

#include "tests/plot_scan/fixture.h"
#include "tests/plot_scan/sampling_fixture.h"

namespace hs_test {
namespace plot_scan_tests {

// ============================================================================
// Plot::DistortedRing::sample  — angle-addition identity (LUT) vs direct
// ============================================================================

/**
 * @brief Verifies DistortedRing::sample with a zero shift function reduces to a
 *        plain ring built via the TrigLUT angle-addition identity, matching a
 *        direct cos/sin construction of the same ring per fragment.
 */
inline void test_distorted_ring_sample_angle_addition_identity() {
  constexpr int W = 64;
  constexpr int H = 64;

  ScratchScope sc(plot_arena());
  Fragments points;
  points.bind(plot_arena(), W + 2);

  math::Basis b =
      math::make_basis(math::Quaternion(1, 0, 0, 0), math::Vector(0, 1, 0));
  const float RADIUS = 0.5f;
  const float PHASE = 0.7f;
  ScalarFn zero_shift = [](float) { return 0.0f; };

  Plot::DistortedRing::sample<W, H>(
      points,
      Render::DistortedRing(Render::Ring(b, RADIUS, PHASE), zero_shift));

  HS_EXPECT_SIZE_OR_RETURN(points, (size_t)(W + 1));

  const std::vector<math::Vector> expected =
      ring_vertices_direct(b, RADIUS, PHASE, W);
  for (int i = 0; i < W; ++i) {
    HS_EXPECT_VEC(points[i].pos, expected[i], 2e-3f);
    HS_EXPECT_NEAR(points[i].pos.length(), 1.0f, 1e-3f);
  }
}

/**
 * @brief Verifies a non-zero shift function moves each sampled vertex to the
 *        colatitude it asks for, and that Render::DistortedRing::point lands on
 *        the same vertex at its progress.
 */
inline void test_distorted_ring_shift_matches_point() {
  constexpr int W = 64;
  constexpr int H = 64;

  ScratchScope sc(plot_arena());
  Fragments points;
  points.bind(plot_arena(), W + 2);

  const math::Basis b =
      math::make_basis(math::Quaternion(0.92387953f, 0.0f, 0.38268343f, 0.0f),
                       math::Vector(0, 1, 0));
  const float RADIUS = 0.5f;
  auto shift_shape = [](float t) {
    return 0.3f * sinf(2.0f * math::PI_F * t) + 0.1f;
  };
  ScalarFn shift_fn = shift_shape;

  const Render::DistortedRing shape(Render::Ring(b, RADIUS), shift_fn);
  Plot::DistortedRing::sample<W, H>(points, shape);
  HS_EXPECT_SIZE_OR_RETURN(points, (size_t)(W + 1));

  for (int i = 0; i < W; ++i) {
    HS_CONTEXT("vertex", static_cast<long long>(i));
    const float progress = float(i) / W;
    const float polar = RADIUS * (math::PI_F / 2.0f) + shift_shape(progress);
    HS_EXPECT_NEAR(math::dot(points[i].pos, b.v), cosf(polar), 2e-3f);

    const math::Vector direct = shape.point(progress);
    HS_EXPECT_NEAR(direct.length(), 1.0f, 1e-3f);
    HS_EXPECT_VEC(points[i].pos, direct, 2e-3f);
  }
}

} // namespace plot_scan_tests
} // namespace hs_test
