/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Frozen-column references and error budgets for column-time rendering. */

#include "core/math/3dmath.h"
#include "core/math/pixel_mapping.h"
#include "core/math/spherical.h"
#include "core/render/spacetime.h"
#include "tests/test_harness.h"
#include "tests/probe_test_util.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <optional>
#include <functional>
#include <span>
#include <type_traits>
#include <vector>

namespace hs_test {

/** @brief Row or column component of a unit diagonal reference shift. */
inline constexpr double DIAGONAL_SHARE = std::numbers::sqrt2 / 2;

/** @brief Captures row-major normalized mean RGB channels from a displayed frame.
 * @tparam W Canvas width.
 * @tparam H Canvas height.
 * @tparam E Effect type.
 * @param effect Effect whose displayed buffer is sampled.
 * @return Normalized mean RGB channel values. */
template <int W, int H, typename E>
std::vector<float> capture_mean_channel(const E &effect) {
  std::vector<float> channel_mean(static_cast<size_t>(W) * H);
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      const auto pixel = effect.get_pixel(x, y);
      channel_mean[static_cast<size_t>(y) * W + x] =
          (pixel.r + pixel.g + pixel.b) / (3.0f * 65535.0f);
    }
  return channel_mean;
}

/** @brief Accumulates arm-cut jumps and their neighbouring column steps.
 * @tparam W Display width.
 * @param before Previous-frame row mean-channel accessor returning double.
 * @param after Current-frame row mean-channel accessor returning double.
 * @param neighbours Number of steps to average on each side of a cut.
 * @param across Accumulated arm-cut steps.
 * @param beside Accumulated mean neighbouring steps. */
template <int W, typename Before, typename After>
void accumulate_arm_cut_seam_steps(Before before, After after, int neighbours,
                                   double &across, double &beside) {
  for (int start : {0, W / 2}) {
    const int last = (start + W - 1) % W;
    across += std::fabs(after(start) - before(last));
    for (int k = 1; k <= neighbours; ++k) {
      beside +=
          std::fabs(after(start + k) - after(start + k - 1)) / (2 * neighbours);
      beside +=
          std::fabs(before(last - k) - before(last - k + 1)) / (2 * neighbours);
    }
  }
}

/** @brief Builds the displacement rotation of a frozen column reference.
 * @tparam W Display width.
 * @tparam H Display height.
 * @param fraction Frozen reference frame fraction.
 * @param rows Signed meridian displacement in display rows.
 * @param columns Signed vertical-axis displacement in display columns.
 * @return Rotation applying the column shift followed by the row shift. */
template <int W, int H>
math::Quaternion displaced_reference_rotation(float fraction, float rows,
                                              float columns) {
  const int column = Spacetime::SamplingSurface<W>::column_at(fraction);
  const auto meridian = math::pixel_to_vector<W, H>(float(column), H / 2.0f);
  const auto across = math::cross(math::Y_AXIS, meridian).normalized();
  return math::make_rotation(across, rows * math::RADIANS_PER_ROW<H>) *
         math::make_rotation(math::Y_AXIS,
                             columns * math::RADIANS_PER_COLUMN<W>);
}

/** @brief Displaces a reference vertex along its meridian without projection.
 * @tparam H Display height.
 * @param point Unit world-space vertex.
 * @param rows Signed colatitude shift in display rows. Positive moves toward -Y.
 * @return Displaced unit vertex; zero displacement preserves every component. */
template <int H>
math::Vector displace_reference_rows(const math::Vector &point, float rows) {
  if (rows == 0.0f)
    return point;
  const double angle = double(rows) * math::RADIANS_PER_ROW<H>;
  const double sine = std::sin(angle), cosine = std::cos(angle);
  const double radius = std::hypot(double(point.x), double(point.z));
  const double displaced_radius = radius * cosine + double(point.y) * sine;
  const double y = double(point.y) * cosine - radius * sine;
  if (radius == 0.0)
    return {float(displaced_radius), float(y), 0.0f};
  const double scale = displaced_radius / radius;
  return {float(double(point.x) * scale), float(y),
          float(double(point.z) * scale)};
}

/** @brief Applies a world-space row shift to a model vertex.
 * @tparam H Display height.
 * @param vertex Unit model-space vertex.
 * @param pose Model-to-world rotation.
 * @param rows Signed colatitude shift in display rows.
 * @return Displaced vertex in model space. */
template <int H>
math::Vector displace_reference_vertex(const math::Vector &vertex,
                                       const math::Quaternion &pose,
                                       float rows) {
  const auto world = math::rotate(vertex, pose);
  return math::rotate(displace_reference_rows<H>(world, rows),
                      pose.conjugate());
}

/** @brief Reference row shifts match analytic colatitude and preserve identity. */
inline void test_reference_row_displacement_is_analytic() {
  constexpr int H = 144;
  for (float theta : {0.137f, 0.7f, 2.2f, 4.7f})
    for (float phi : {0.001f, 0.4f, 1.2f, 3.1405f}) {
      const math::Vector point = math::Vector::from_spherical(theta, phi);
      const auto identity = displace_reference_rows<H>(point, 0.0f);
      HS_EXPECT_EQ(identity.x, point.x);
      HS_EXPECT_EQ(identity.y, point.y);
      HS_EXPECT_EQ(identity.z, point.z);
      for (float rows : {-0.2f, -0.001f, 0.001f, 0.2f}) {
        const auto shifted = displace_reference_rows<H>(point, rows);
        const double colatitude =
            double(phi) + double(rows) * math::RADIANS_PER_ROW<H>;
        HS_EXPECT_NEAR(shifted.x,
                       std::sin(colatitude) * std::cos(double(theta)), 2e-6);
        HS_EXPECT_NEAR(shifted.y, std::cos(colatitude), 2e-6);
        HS_EXPECT_NEAR(shifted.z,
                       std::sin(colatitude) * std::sin(double(theta)), 2e-6);
        HS_EXPECT_NEAR(math::dot(shifted, shifted), 1.0f, 1e-6f);
      }
    }
  for (float rows : {-0.2f, -0.001f, 0.001f, 0.2f}) {
    const auto shifted = displace_reference_rows<H>({0, 1, 0}, rows);
    const double angle = double(rows) * math::RADIANS_PER_ROW<H>;
    HS_EXPECT_NEAR(shifted.x, std::sin(angle), 2e-6);
    HS_EXPECT_NEAR(shifted.y, std::cos(angle), 2e-6);
    HS_EXPECT_EQ(shifted.z, 0.0f);
  }
}

/// Reference displacement in the render callable's own units.
inline constexpr float DISPLACEMENT = 0.2f;
/// Absolute allowance on summed mean-channel error.
inline constexpr float ERROR_FLOOR = 1e-5f;

/** @brief Computes the whole-frame temporal error limit.
 * @param endpoint_error Summed endpoint-render error.
 * @param share Fraction of the twentieth-error budget.
 * @return The scaled limit with its absolute error floor. */
inline float temporal_frame_error_limit(float endpoint_error, float share) {
  return share * endpoint_error / 20.0f + ERROR_FLOOR;
}

/** @brief Tests the whole-frame temporal error against the endpoint budget.
 * @param error Summed mean-channel error over the frame.
 * @param endpoint_error Summed endpoint-render error over the frame.
 * @param share Fraction of the twentieth-error limit the frame may use.
 * @return Whether the temporal frame satisfies the scaled limit. */
inline bool temporal_frame_error_within_budget(float error,
                                               float endpoint_error,
                                               float share = 1.0f) {
  return error <= temporal_frame_error_limit(endpoint_error, share);
}

/** @brief Controls frozen-column displacement and frame budgets. */
struct SeamCompareOptions {
  float share = 1.0f;         ///< Share of the frame error budget.
  bool bidirectional = false; ///< Compare both displacement directions.
  /// Requires endpoint error above 0.01 and applies the whole-frame budget.
  bool require_motion = true;
  /// Optional wider budget for (column, fraction, frozen mean channels,
  /// budget).
  std::function<float(int, float, std::span<const float>, float)>
      widen_budget{};
};

/** @brief Accumulated frozen-column comparison measurements. */
struct SeamCompareResult {
  float total;          ///< Temporal rendering error.
  float endpoint_total; ///< Endpoint rendering error.
  float energy;         ///< Summed frozen-reference mean channel.
};

/** @brief Compares columns and whole-frame error with frozen geometry.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam Render Render callable returning frame pixels.
 * @param render Callable (timed, fraction, displacement). Displacement is
 *        zero or a signed @c DISPLACEMENT in the callable's own units.
 * @param name Diagnostic label.
 * @param options Displacement and whole-frame budget controls.
 * @return Summed temporal error, endpoint error and reference energy. */
template <int W, int H, typename Render>
SeamCompareResult seam_compare_render(Render render, const char *name,
                                      const SeamCompareOptions &options = {}) {
  const auto actual = render(true, 1.0f, 0.0f);
  const auto endpoint = render(false, 1.0f, 0.0f);
  float total = 0.0f, endpoint_total = 0.0f, displaced_total = 0.0f;
  float worst = 0.0f, energy = 0.0f;
  int displacement_failures = 0;
  for (int column = 0; column < W / 2; ++column) {
    const float fraction = Spacetime::SamplingSurface<W>::time(column);
    const auto frozen = render(false, fraction, 0.0f);
    const auto shifted = render(false, fraction, DISPLACEMENT);
    std::optional<std::remove_cvref_t<decltype(shifted)>> opposite;
    if (options.bidirectional)
      opposite.emplace(render(false, fraction, -DISPLACEMENT));
    for (int x : {column, column + W / 2}) {
      float error = 0.0f, endpoint_error = 0.0f, displaced_error = 0.0f;
      float opposite_error = 0.0f;
      for (int y = 0; y < H; ++y) {
        const size_t index = y * W + x;
        energy += frozen[index];
        error += fabsf(actual[index] - frozen[index]);
        endpoint_error += fabsf(endpoint[index] - frozen[index]);
        displaced_error += fabsf(shifted[index] - frozen[index]);
        if (opposite)
          opposite_error += fabsf((*opposite)[index] - frozen[index]);
      }
      displaced_error = std::max(displaced_error, opposite_error);
      if (error > displaced_error + ERROR_FLOOR && options.widen_budget)
        displaced_error =
            options.widen_budget(x, fraction, frozen, displaced_error);
      total += error;
      endpoint_total += endpoint_error;
      displaced_total += displaced_error;
      worst = std::max(worst, error);
      if (error > displaced_error + ERROR_FLOOR) {
        std::printf("  frozen %s column %d: error=%.9f displaced=%.9f\n", name,
                    x, error, displaced_error);
        ++displacement_failures;
      }
    }
  }
  std::printf("  frozen %s: error=%.6f endpoint=%.6f displaced=%.6f "
              "worst_column=%.6f",
              name, total, endpoint_total, displaced_total, worst);
  if (options.require_motion)
    std::printf(" frame_limit=%.6f",
                temporal_frame_error_limit(endpoint_total, options.share));
  std::printf(" displacement_failures=%d\n", displacement_failures);
  if (options.require_motion) {
    HS_EXPECT_GT(endpoint_total, 0.01f);
    HS_EXPECT(temporal_frame_error_within_budget(total, endpoint_total,
                                                 options.share),
              "whole-frame error is within its share of one twentieth of "
              "endpoint error");
  }
  HS_EXPECT_EQ(displacement_failures, 0);
  return {total, endpoint_total, energy};
}

/** @brief The endpoint budget is shared across columns and retains its scale. */
inline void test_temporal_oracle_uses_whole_frame_endpoint_budget() {
  HS_EXPECT(temporal_frame_error_within_budget(0.04f, 1.0f),
            "error within one twentieth");
  HS_EXPECT(!temporal_frame_error_within_budget(0.06f, 1.0f),
            "error above one twentieth");
  HS_EXPECT(!temporal_frame_error_within_budget(0.04f, 1.0f, 0.5f),
            "error above half of one twentieth");
  const auto compare = [](float timed_error, float endpoint_error,
                          const SeamCompareOptions &options = {}) {
    const auto render = [=](bool timed, float fraction, float displacement) {
      std::array<float, 4> pixels{};
      if (timed)
        pixels[0] = timed_error;
      else if (displacement != 0.0f)
        pixels.fill(0.1f);
      else if (fraction == 1.0f)
        pixels[1] = endpoint_error;
      return pixels;
    };
    seam_compare_render<4, 1>(render, "distributed endpoint budget", options);
  };
  compare(0.02f, 1.0f);
  expect_probe_failures([&] { compare(0.06f, 1.0f); }, 1, "whole-frame error");
  expect_probe_failures([&] { compare(0.04f, 1.0f, {.share = 0.5f}); }, 1,
                        "whole-frame error");
  expect_probe_failures([&] { compare(0.0f, 0.0f); }, 1,
                        "endpoint_total > 0.01f");
}

/** @brief Frozen-column oracle detects violations and honors optional budgets. */
inline void test_temporal_oracle_displacement_branches() {
  const auto violating = [](bool timed, float, float displacement) {
    std::array<float, 4> pixels{};
    pixels[0] = timed ? 0.05f : displacement < 0 ? 0.1f : 0.0f;
    return pixels;
  };
  const auto check = [&](const SeamCompareOptions &options, int failures) {
    expect_probe_failures(
        [&] { seam_compare_render<4, 1>(violating, "oracle probe", options); },
        failures, failures ? "frozen oracle probe column 0" : nullptr);
  };
  check({.require_motion = false}, 1);
  check({.bidirectional = true, .require_motion = false}, 0);
  check({.require_motion = false,
         .widen_budget = [](int, float, std::span<const float>,
                            float) { return 0.1f; }},
        0);
}

} // namespace hs_test
