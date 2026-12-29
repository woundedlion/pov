/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file temporal_copies.h
 * @brief Selected-copy timed transforms match spatial fan-out. */

#include "tests/filter/context.h"

namespace hs_test::filter_tests {

/** @brief Checks a selected copy against the corresponding ordinary emission.
 * @param stage Spatial replicator under test.
 * @param reference Expected copy transform. */
template <typename Stage, typename Reference>
void check_timed_spatial_copies(Stage &stage, Reference reference) {
  StubEffect effect(288, 144);
  Canvas canvas(effect);
  const math::Vector source = math::Vector(0.3f, 0.5f, 0.7f).normalized();
  const math::Vector second = math::Vector(-0.6f, 0.2f, 0.4f).normalized();
  const math::Basis BASIS{math::X_AXIS, math::Y_AXIS, math::Z_AXIS};
  const Pixel COLOR(73, 91, 129);
  const auto check_payload = [&](const Pixel &pixel, float age, float alpha) {
    HS_EXPECT_EQ(pixel, COLOR);
    HS_EXPECT_EQ(age, 7.0f);
    HS_EXPECT_EQ(alpha, 0.4f);
  };
  std::vector<math::Vector> expected;
  stage.plot(
      source, COLOR, 7.0f, 0.4f,
      [&](const math::Vector &v, const Pixel &pixel, float age, float alpha) {
        check_payload(pixel, age, alpha);
        expected.push_back(v);
      });
  HS_EXPECT_SIZE_OR_RETURN(expected, stage.copy_count());
  for (int copy = 0; copy < stage.copy_count(); ++copy) {
    HS_CONTEXT("copy", copy);
    auto check_reference = [&](const math::Vector &got,
                               const math::Vector &input) {
      const auto independent = reference(input, copy);
      HS_EXPECT_NEAR(got.x, independent[0], 2e-6);
      HS_EXPECT_NEAR(got.y, independent[1], 2e-6);
      HS_EXPECT_NEAR(got.z, independent[2], 2e-6);
      if (copy == 0) {
        HS_EXPECT_EQ(got.x, input.x);
        HS_EXPECT_EQ(got.y, input.y);
        HS_EXPECT_EQ(got.z, input.z);
      }
    };
    check_reference(expected[copy], source);
    stage.select_copy(copy);
    for (float t : {0.0f, 0.25f, 1.0f}) {
      const auto selected = stage.at_time(canvas, source, t);
      check_reference(selected, source);
      int emitted = 0;
      stage.plot_at(canvas, source, COLOR, 7.0f, 0.4f, t,
                    [&](const math::Vector &v, const Pixel &pixel, float age,
                        float alpha) {
                      check_reference(v, source);
                      check_payload(pixel, age, alpha);
                      ++emitted;
                    });
      HS_EXPECT_EQ(emitted, 1);
    }
    for (bool planar : {false, true}) {
      int culled = 0;
      const bool visible = stage.cull_edge_timed(
          source, second, planar ? &BASIS : nullptr,
          [&](const math::Vector &a, const math::Vector &b,
              const math::Basis *transformed) {
            check_reference(a, source);
            check_reference(b, second);
            HS_EXPECT_EQ(transformed != nullptr, planar);
            if (transformed) {
              check_reference(transformed->u, BASIS.u);
              check_reference(transformed->v, BASIS.v);
              check_reference(transformed->w, BASIS.w);
            }
            ++culled;
            return false;
          });
      HS_EXPECT_FALSE(visible);
      HS_EXPECT_EQ(culled, 1);
    }
  }
}

/** @brief Checks the selected copy against an independent transform.
 * @tparam Stage Timed copy stage type.
 * @tparam Reference Independent transform type.
 * @param stage Stage under test.
 * @param reference Computes the expected position for a copy index.
 * @param copy Expected copy index. */
template <typename Stage, typename Reference>
void expect_timed_selected_copy(Stage &stage, Reference reference, int copy) {
  StubEffect effect(288, 144);
  Canvas canvas(effect);
  const math::Vector source = math::Vector(0.3f, 0.5f, 0.7f).normalized();
  const auto expected = reference(source, copy);
  const auto actual = stage.at_time(canvas, source, 0.25f);
  HS_EXPECT_NEAR(actual.x, expected[0], 2e-6);
  HS_EXPECT_NEAR(actual.y, expected[1], 2e-6);
  HS_EXPECT_NEAR(actual.z, expected[2], 2e-6);
}

/** @brief Checks selected-copy index saturation at both bounds.
 * @tparam Stage Timed copy stage type.
 * @tparam Reference Independent transform type.
 * @param stage Stage under test.
 * @param reference Computes the expected position for a copy index. */
template <typename Stage, typename Reference>
void expect_timed_copy_clamps(Stage &stage, Reference reference) {
  stage.select_copy(-1);
  expect_timed_selected_copy(stage, reference, 0);
  stage.select_copy(stage.copy_count());
  expect_timed_selected_copy(stage, reference, stage.copy_count() - 1);
}

/** @brief Timed Y-axis copies select the analytic spatial rotation. */
inline void test_timed_replicate_selected_copy() {
  Filter::World::Replicate<288> stage(288);
  auto reference = [&](const math::Vector &v, int copy) {
    const double angle = 2.0 * double(math::PI_F) * copy / stage.copy_count();
    return std::array<double, 3>{v.x * std::cos(angle) + v.z * std::sin(angle),
                                 double(v.y),
                                 v.z * std::cos(angle) - v.x * std::sin(angle)};
  };
  check_timed_spatial_copies(stage, reference);
  stage.set_count(3);
  expect_timed_selected_copy(stage, reference, 2);
  check_timed_spatial_copies(stage, reference);
  expect_timed_copy_clamps(stage, reference);
}

/** @brief Timed vertex copies use the selected stored rotation. */
inline void test_timed_vertex_replicate_selected_copy() {
  const std::array<math::Vector, 4> VERTICES{math::X_AXIS, math::Y_AXIS,
                                             math::Z_AXIS, -math::X_AXIS};
  Filter::World::VertexReplicate<4> stage(VERTICES);
  auto antipode = [&](const math::Vector &v) {
    math::Vector result{};
    int count = 0;
    stage.plot(v, Pixel(1, 2, 3), 0.0f, 1.0f,
               [&](const math::Vector &point, const Pixel &, float, float) {
                 if (++count == 4)
                   result = point;
               });
    HS_EXPECT_EQ(count, 4);
    return result;
  };
  const auto x = antipode(math::X_AXIS);
  const auto y = antipode(math::Y_AXIS);
  const auto z = antipode(math::Z_AXIS);
  HS_EXPECT_NEAR((x + math::X_AXIS).magnitude(), 0.0f, 2e-6f);
  HS_EXPECT_NEAR(y.magnitude(), 1.0f, 2e-6f);
  HS_EXPECT_NEAR(z.magnitude(), 1.0f, 2e-6f);
  HS_EXPECT_NEAR(math::dot(x, y), 0.0f, 2e-6f);
  HS_EXPECT_NEAR((math::cross(x, y) - z).magnitude(), 0.0f, 2e-6f);
  const auto reference = [&](const math::Vector &v, int copy) {
    if (copy == 3) {
      const auto point = antipode(v);
      return std::array<double, 3>{point.x, point.y, point.z};
    }
    const std::array<std::array<double, 3>, 3> copies{
        {{v.x, v.y, v.z}, {-v.y, v.x, v.z}, {-v.z, v.y, v.x}}};
    return copies[copy];
  };
  check_timed_spatial_copies(stage, reference);
  expect_timed_copy_clamps(stage, reference);
}

} // namespace hs_test::filter_tests
