/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Retained temporal endpoint poses.
 */

#include "tests/plot_scan/fixture.h"

namespace hs_test {
namespace plot_scan_tests {

/** @brief Retained endpoints collapse at birth, reset and flat draws, then resume from the last flat endpoint. */
inline void test_retained_endpoint_lifecycle() {
  struct Endpoint {
    int frame;
    float opacity;
    bool operator==(const Endpoint &) const = default;
  };
  using History = Spacetime::Retained<Endpoint>;
  static_assert(std::is_trivially_copyable_v<History>);
  static_assert(
      std::same_as<decltype(History{}.start(Endpoint{1, 0.5f})), Endpoint>);
  const ScopedTemporalSampling timed(true);
  History history;
  HS_EXPECT_FALSE(history.initialized);
  HS_EXPECT_TRUE(history.start({3, 0.25f}) == Endpoint(3, 0.25f));
  history.capture({3, 0.25f});
  HS_EXPECT_TRUE(history.initialized);
  Endpoint end{4, 0.5f};
  auto start = history.start(end);
  end.opacity = 1.0f;
  HS_EXPECT_TRUE(start == Endpoint(3, 0.25f));
  history.capture(end);
  HS_EXPECT_TRUE(history.start({5, 0.75f}) == Endpoint(4, 1.0f));
  history.reset();
  HS_EXPECT_FALSE(history.initialized);
  HS_EXPECT_TRUE(history.start({7, 0.5f}) == Endpoint(7, 0.5f));
  history.capture({7, 0.5f});
  Spacetime::set_flat_surface(true);
  HS_EXPECT_TRUE(history.start({8, 0.75f}) == Endpoint(8, 0.75f));
  history.capture({8, 0.75f});
  HS_EXPECT_TRUE(history.start({9, 1.0f}) == Endpoint(9, 1.0f));
  history.capture({9, 1.0f});
  Spacetime::set_flat_surface(false);
  HS_EXPECT_TRUE(history.start({10, 0.5f}) == Endpoint(9, 1.0f));
  History replacement;
  HS_EXPECT_FALSE(replacement.initialized);
  HS_EXPECT_TRUE(replacement.start({12, 0.25f}) == Endpoint(12, 0.25f));
}

/**
 * @brief Advances an orientation one frame through three sub-steps about
 *        changing axes, as a motion animation's upsampled history does.
 * @param orientation Orientation to advance; its history becomes the frame's.
 * @param frame Frame number, varying the axes.
 * @param angle Rotation per sub-step, radians.
 */
inline void advance_turning_history(math::Orientation<> &orientation, int frame,
                                    float angle) {
  orientation.collapse();
  for (int step = 1; step <= 3; ++step) {
    const float phase = 0.9f * static_cast<float>(frame) + 1.7f * step;
    const math::Vector axis =
        math::Vector(cosf(phase), 0.6f, sinf(phase)).normalized();
    orientation.push(math::make_rotation(axis, angle) * orientation.get());
  }
}

/**
 * @brief Largest elementwise difference between two rotation matrices.
 * @param a,b The matrices.
 * @return The largest absolute entry of `a - b`.
 */
inline float matrix_distance(const math::RotationMatrix &a,
                             const math::RotationMatrix &b) {
  float worst = 0.0f;
  for (const math::Vector d : {a.r0 - b.r0, a.r1 - b.r1, a.r2 - b.r2}) {
    worst = fold_worst(worst, fabsf(d.x));
    worst = fold_worst(worst, fabsf(d.y));
    worst = fold_worst(worst, fabsf(d.z));
  }
  return worst;
}

/**
 * @brief Whether two rotation matrices are bit-identical.
 * @param a,b The matrices.
 * @return True when every entry matches exactly.
 */
inline bool same_matrix(const math::RotationMatrix &a,
                        const math::RotationMatrix &b) {
  return std::memcmp(&a, &b, sizeof(a)) == 0;
}

/**
 * @brief Whether a table entry holds a pose's matrix: its stored first two
 *        rows bit-identical, its third, their cross product, within rounding.
 * @param entry Table entry.
 * @param pose Matrix expanded from the pose.
 * @return True when the entry holds the pose.
 */
inline bool same_pose(const math::RotationMatrix &entry,
                      const math::RotationMatrix &pose) {
  const math::Vector third = entry.r2 - pose.r2;
  return std::memcmp(&entry.r0, &pose.r0, sizeof(pose.r0)) == 0 &&
         std::memcmp(&entry.r1, &pose.r1, sizeof(pose.r1)) == 0 &&
         math::dot(third, third) <= 1e-12f;
}

/** @brief History bounds follow interval turns while stationary poses require matching components. */
inline void test_history_turn_bounds_and_stationary_components() {
  const math::Quaternion history[] = {math::make_rotation(math::X_AXIS, 0.0f),
                                      math::make_rotation(math::X_AXIS, 0.6f),
                                      math::make_rotation(math::X_AXIS, 0.6f),
                                      math::make_rotation(math::X_AXIS, 0.9f)};
  const auto turn = Spacetime::history_turn(history, 4);
  HS_EXPECT_NEAR(turn.arc, .9f, 1e-5f);
  HS_EXPECT_NEAR(turn.rate, 1.8f, 1e-5f);
  const auto held = Spacetime::history_turn(history, 1);
  HS_EXPECT_EQ(held.arc, 0.0f);
  HS_EXPECT_EQ(held.rate, 0.0f);

  const math::Quaternion opposite[] = {history[1], -1.0f * history[1]};
  const auto same_rotation = Spacetime::history_turn(opposite, 2);
  HS_EXPECT_NEAR(same_rotation.arc, 0.0f, 1e-6f);
  HS_EXPECT_NEAR(same_rotation.rate, 0.0f, 1e-6f);
  HS_EXPECT_FALSE(Spacetime::history_stationary(opposite, 2));

  const auto q = math::Quaternion(.7f, .2f, .3f, .6f).normalized();
  for (int component = 0; component < 4; ++component) {
    HS_CONTEXT("component", component);
    auto changed = q;
    float *values[] = {&changed.r, &changed.v.x, &changed.v.y, &changed.v.z};
    *values[component] = -*values[component];
    const math::Quaternion pair[] = {q, changed};
    HS_EXPECT_FALSE(Spacetime::history_stationary(pair, 2));
  }
}

/** @brief The pose table follows the sub-frame history at every column time
 *         and starts each frame where the last ended. */
inline void test_pose_table_follows_history_path() {
  for (const float angle : {0.09f, 0.02f}) {
    HS_CONTEXT("step milliradians", static_cast<int>(angle * 1000.0f));
    for (const int width : {288, 96}) {
      HS_CONTEXT("width", width);
      const int half = width / 2;
      ScratchScope storage(scratch_arena_a);
      Spacetime::PoseTable table;
      const size_t before = scratch_arena_a.get_offset();
      table.bind(scratch_arena_a, width);
      HS_EXPECT_LE(scratch_arena_a.get_offset() - before,
                   Spacetime::PoseTable::storage_bytes(width));
      math::Orientation<> orientation(math::make_rotation(math::X_AXIS, 0.3f));
      math::RotationMatrix previous_end;
      float history_error = 0.0f, endpoint_departure = 0.0f;
      for (int frame = 0; frame < 6; ++frame) {
        advance_turning_history(orientation, frame, angle);
        table.build(orientation);
        HS_EXPECT_EQ(table.times(), half);
        HS_EXPECT_FALSE(table.stationary());
        const math::SlerpArc endpoints(orientation.get(0), orientation.get());
        for (int c = 0; c < half; ++c) {
          const float t = Spacetime::surface_time(c, width);
          const math::RotationMatrix want(orientation.sample(t));
          history_error =
              fold_worst(history_error, matrix_distance(table.at(c), want));
          endpoint_departure = fold_worst(
              endpoint_departure,
              matrix_distance(math::RotationMatrix(endpoints.sample(t)), want));
          HS_EXPECT_TRUE(same_matrix(table.column(c), table.at(c)));
          HS_EXPECT_TRUE(same_matrix(table.column(c + half), table.at(c)));
        }
        HS_EXPECT_TRUE(
            same_pose(table.at(half), math::RotationMatrix(orientation.get())));
        HS_EXPECT_TRUE(
            same_pose(table.at(0), math::RotationMatrix(orientation.get(0))));
        if (frame > 0)
          HS_EXPECT_TRUE(same_matrix(table.at(0), previous_end));
        previous_end = table.at(half);
      }
      HS_EXPECT_LT(history_error, 2e-6f);
      // The history bends away from its endpoint slerp, so an endpoint-only
      // table fails the comparison above.
      HS_EXPECT_GT(endpoint_departure, 100.0f * 2e-6f);
    }
  }
}

/** @brief A one-pose history fills the table with that pose, still. */
inline void test_pose_table_holds_a_still_history() {
  constexpr int W = 288;
  ScratchScope storage(scratch_arena_a);
  Spacetime::PoseTable table;
  table.bind(scratch_arena_a, W);
  const math::Orientation<> still(math::make_rotation(math::Z_AXIS, 1.1f));
  table.build(still);
  HS_EXPECT_TRUE(table.stationary());
  const math::RotationMatrix pose(still.get());
  for (int c = 0; c <= W / 2; ++c)
    HS_EXPECT_TRUE(same_pose(table.at(c), pose));
}

/** @brief Rotation through the table selects column knots within arithmetic
 *         roundoff and tracks the history path between them. */
inline void test_pose_table_rotates_between_column_times() {
  for (const int W : {256, 288}) {
    const int HALF = W / 2;
    HS_CONTEXT("width", W);
    ScratchScope storage(scratch_arena_a);
    Spacetime::PoseTable table;
    table.bind(scratch_arena_a, W);
    math::Orientation<> orientation;
    advance_turning_history(orientation, 2, 0.12f);
    table.build(orientation);
    const math::Vector v = math::Vector(0.3f, -0.5f, 0.81f).normalized();
    float worst = 0.0f;
    auto reference = [&](int column) {
      const auto matrix = table.at(column);
      const double a[] = {matrix.r0.x, matrix.r0.y, matrix.r0.z};
      const double b[] = {matrix.r1.x, matrix.r1.y, matrix.r1.z};
      const double p[] = {v.x, v.y, v.z};
      return std::array<double, 3>{a[0] * p[0] + a[1] * p[1] + a[2] * p[2],
                                   b[0] * p[0] + b[1] * p[1] + b[2] * p[2],
                                   (a[1] * b[2] - a[2] * b[1]) * p[0] +
                                       (a[2] * b[0] - a[0] * b[2]) * p[1] +
                                       (a[0] * b[1] - a[1] * b[0]) * p[2]};
    };
    for (int c = 0; c <= HALF; ++c) {
      HS_CONTEXT("column", c);
      const float t = static_cast<float>(c) / HALF;
      const auto exact = reference(c);
      const math::Vector got = table.rotate(v, t);
      const auto matrix = table.at(c);
      const double U = std::numeric_limits<float>::epsilon() / 2.0;
      const double GAMMA = 8 * U / (1 - 8 * U);
      const double cross_scale = (fabs(double(matrix.r0.y) * matrix.r1.z) +
                                  fabs(double(matrix.r0.z) * matrix.r1.y)) *
                                     fabs(double(v.x)) +
                                 (fabs(double(matrix.r0.z) * matrix.r1.x) +
                                  fabs(double(matrix.r0.x) * matrix.r1.z)) *
                                     fabs(double(v.y)) +
                                 (fabs(double(matrix.r0.x) * matrix.r1.y) +
                                  fabs(double(matrix.r0.y) * matrix.r1.x)) *
                                     fabs(double(v.z));
      const auto left = reference(std::max(0, c - 1));
      const auto right = reference(std::min(HALF, c + 1));
      const double actual[] = {got.x, got.y, got.z};
      const math::Vector rows[] = {matrix.r0, matrix.r1};
      for (int axis = 0; axis < 3; ++axis) {
        const double scale = axis == 2 ? cross_scale
                                       : fabs(double(rows[axis].x) * v.x) +
                                             fabs(double(rows[axis].y) * v.y) +
                                             fabs(double(rows[axis].z) * v.z);
        const double slope = std::max(fabs(exact[axis] - left[axis]),
                                      fabs(right[axis] - exact[axis]));
        // Cross/dot/lerp: gamma(8); quotient/product: at most 2u column drift.
        const double bound = GAMMA * scale + 2 * U * HALF * slope;
        HS_EXPECT_LT(bound, 2e-6);
        HS_EXPECT_NEAR(actual[axis], exact[axis], bound);
      }
      if (W == 256) {
        HS_EXPECT_EQ(t * HALF, static_cast<float>(c));
        int axis = 0;
        const float row0[] = {matrix.r0.x, matrix.r0.y, matrix.r0.z};
        const float row1[] = {matrix.r1.x, matrix.r1.y, matrix.r1.z};
        for (const auto &unit : {math::X_AXIS, math::Y_AXIS, math::Z_AXIS}) {
          const auto selected = table.rotate(unit, t);
          HS_EXPECT_EQ(selected.x, row0[axis]);
          HS_EXPECT_EQ(selected.y, row1[axis]);
          ++axis;
        }
      }
      if (W == 288 && c < W / 2) {
        const float between = (static_cast<float>(c) + 0.37f) / (W / 2);
        worst = fold_worst(worst, (table.rotate(v, between) -
                                   math::rotate(v, orientation.sample(between)))
                                      .magnitude());
      }
    }
    HS_EXPECT_LT(worst, 2e-6f);
  }
}

/** @brief The column pose generator samples a two-pose history as
 *         math::SlerpArc does. */
inline void test_column_poses_match_endpoint_slerp() {
  constexpr int W = 288;
  const math::Quaternion ends[] = {
      math::make_rotation(math::Y_AXIS, 0.2f),
      -math::make_rotation(math::Vector(0.3f, 1.0f, 0.2f).normalized(), 0.5f)};
  const math::SlerpArc arc(ends[0], ends[1]);
  int visited = 0;
  float worst = 0.0f;
  Spacetime::for_each_time_pose(
      ends, 2, W, [&](int c, const math::Quaternion &pose) {
        HS_EXPECT_EQ(c, visited);
        ++visited;
        const math::Quaternion want =
            arc.sample(Spacetime::SamplingSurface<W>::time(c));
        worst = fold_worst(worst, sqrtf((pose - want).squared_magnitude()));
      });
  HS_EXPECT_EQ(visited, W / 2);
  HS_EXPECT_LT(worst, 1e-6f);
}

/** @brief Rotation vectors carry endpoint points across short and signed steps. */
inline void test_rotation_vector_endpoints() {
  const math::Quaternion previous = math::make_rotation(math::X_AXIS, 0.7f);
  const math::Vector point = math::Vector(0.3f, 0.4f, 0.5f).normalized();
  for (float angle : {0.0f, 1e-7f, 0.4f, 2.9f}) {
    for (float sign : {-1.0f, 1.0f}) {
      const math::Quaternion current =
          sign * (math::make_rotation(math::Y_AXIS, angle) * previous);
      const math::Vector turn = Spacetime::rotation_vector(previous, current);
      const math::Vector from = math::rotate(point, previous);
      const math::Vector expected = math::rotate(point, current);
      const math::Vector actual = Spacetime::rotate_by(from, turn);
      HS_EXPECT_NEAR(math::dot(actual - expected, actual - expected), 0.0f,
                     1e-10f);
      const math::Quaternion history[] = {previous, current};
      const auto bound = Spacetime::history_turn(history, 2);
      HS_EXPECT_EQ(bound.arc,
                   Spacetime::rotation_angle(current * previous.conjugate()));
      HS_EXPECT_EQ(bound.rate, bound.arc);
    }
  }
}

} // namespace plot_scan_tests
} // namespace hs_test
