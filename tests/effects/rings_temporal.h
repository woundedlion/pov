/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file rings_temporal.h
 * @brief Frozen-column oracles for growing and warped rings. */

#include <charconv>
#include <cstring>

#include "tests/effects/fixture.h"

namespace hs_test::effects_tests {

/** @brief Requires lit, matching intensity on opposite arms. */
inline void expect_arm_symmetric(std::span<const float> pixels) {
  float energy = 0;
  for (int y = 0; y < DEFAULT_H; ++y)
    for (int x = 0; x < DEFAULT_W / 2; ++x) {
      energy += pixels[y * DEFAULT_W + x];
      HS_EXPECT_NEAR(pixels[y * DEFAULT_W + x],
                     pixels[y * DEFAULT_W + x + DEFAULT_W / 2],
                     2.0f / 65535.0f);
    }
  HS_EXPECT_GT(energy, 0.01f);
}

/** @brief Frozen ring geometry and mean RGB comparisons. */
struct RingTemporalOracle {
  /** @brief Direction of a physical reference displacement. */
  enum class Direction { NORMAL, AZIMUTH, MERIDIAN };
  /** @brief Signed physical reference displacement. */
  struct Offset {
    float pixels;        /**< Row-pitch pixel distance. */
    Direction direction; /**< Unit tangent direction. */
    /** @brief Sets a reference displacement.
     * @param pixels Signed pixel distance.
     * @param direction Tangent direction. */
    Offset(float pixels, Direction direction = Direction::NORMAL)
        : pixels(pixels), direction(direction) {}
  };
  /** @brief Selects a focused scenario when requested by the native runner.
   * @param scenario Scenario number.
   * @return Whether this scenario is selected; a rejected filter selects all. */
  static bool selected(int scenario) {
    const char *filter = hs_test::env_var("HS_RING_TEMPORAL_SCENARIO");
    if (!filter || !*filter)
      return true;
    const char *end = filter + std::strlen(filter);
    int wanted = 0;
    const auto parsed = std::from_chars(filter, end, wanted);
    if (parsed.ec != std::errc{} || parsed.ptr != end || wanted < 0 ||
        wanted > 5) {
      HS_EXPECT(false, "HS_RING_TEMPORAL_SCENARIO must be a scenario number "
                       "from 0 to 5");
      return true;
    }
    return wanted == scenario;
  }

  /** @brief Displaces geometry along the offset's tangent direction.
   * @param point Unit direction.
   * @param stroke Tangent along the stroke.
   * @param offset Signed physical displacement.
   * @return Direction turned along the selected unit tangent. */
  static math::Vector displace(const math::Vector &point,
                               const math::Vector &stroke, Offset offset) {
    if (offset.pixels == 0.0f)
      return point;
    const double r = std::hypot(double(point.x), double(point.z));
    const math::Vector azimuth =
        r > 0.0 ? math::Vector(float(-point.z / r), 0, float(point.x / r))
                : math::X_AXIS;
    math::Vector tangent = math::normalized_or(math::cross(stroke, point),
                                               math::cross(azimuth, point));
    if (offset.direction == Direction::AZIMUTH)
      tangent = azimuth;
    if (offset.direction == Direction::MERIDIAN)
      tangent = math::cross(azimuth, point);
    const double angle =
        double(offset.pixels) * math::RADIANS_PER_ROW<DEFAULT_H>;
    return (point * float(std::cos(angle)) + tangent * float(std::sin(angle)))
        .normalized();
  }

  /** @brief Draws independently evaluated vertices at one frozen instant.
   * @param canvas Destination canvas.
   * @param vertex Independent vertex evaluator.
   * @param shader Frozen fragment shader.
   * @param rows Reference displacement in pixels.
   * @param fraction Frozen frame fraction.
   * @param stride Material-grid spacing. */
  template <typename Vertex, typename Shader>
  static void frozen(Canvas &canvas, Vertex vertex, Shader shader, Offset rows,
                     float fraction, int stride) {
    ScratchScope storage(scratch_arena_a);
    const int count = DEFAULT_W / stride;
    auto *points = scratch_arena_a.allocate_n<math::Vector>(DEFAULT_W);
    auto *unshifted = scratch_arena_a.allocate_n<math::Vector>(DEFAULT_W);
    auto *starts = scratch_arena_a.allocate_n<math::Vector>(DEFAULT_W);
    auto *ends = scratch_arena_a.allocate_n<math::Vector>(DEFAULT_W);
    ArenaVector<Plot::Mesh::Edge> edges(scratch_arena_a, DEFAULT_W);
    for (int i = 0; i < count; ++i) {
      unshifted[i] = vertex(i * stride, fraction);
      starts[i] = vertex(i * stride, 0.0f);
      ends[i] = vertex(i * stride, 1.0f);
    }
    for (int i = 0; i < count; ++i)
      points[i] = displace(unshifted[i],
                           unshifted[(i + 1) % count] -
                               unshifted[(i + count - 1) % count],
                           rows);
    Pipeline<DEFAULT_W, DEFAULT_H,
             Filter::Screen::AntiAlias<DEFAULT_W, DEFAULT_H>>
        pipeline;
    Plot::PointRoute<DEFAULT_W, DEFAULT_H> route;
    route.prepare(canvas, 0.0f);
    for (int i = 0; i < count; ++i) {
      const int next = (i + 1) % count;
      const math::Vector first[2] = {starts[i], starts[next]};
      const math::Vector last[2] = {ends[i], ends[next]};
      auto shade = [&](float) {
        Fragment f;
        f.pos = points[i];
        shader(f.pos, f);
        return f.color;
      };
      Plot::GeodesicEdgeSampler arcs[2];
      if (Plot::EdgeWorldsheet::steady_lattice_resident<DEFAULT_W, DEFAULT_H>(
              first, last, 1, arcs) == 1 &&
          Plot::EdgeWorldsheet::pieces_of<DEFAULT_W, DEFAULT_H>(arcs[0]) <=
              0.5f &&
          Plot::EdgeWorldsheet::pieces_of<DEFAULT_W, DEFAULT_H>(arcs[1]) <=
              0.5f)
        route.plot(
            pipeline, canvas, points[i], [&] { return points[i]; }, shade);
      else
        edges.push_back({uint16_t(i), uint16_t(next)});
    }
    Plot::GeometryCallback geometry;
    geometry.chained = true;
    geometry.rigid_lattice = true;
    Plot::Mesh::draw_columns<DEFAULT_W, DEFAULT_H>(
        pipeline, canvas, Plot::Mesh::VertexSpan{{points, size_t(count)}},
        edges, shader, geometry, 0);
  }

  /** @brief Reads the displayed mean RGB value of each pixel.
   * @param effect Displayed effect.
   * @return Row-major normalized mean RGB channels. */
  template <typename FX> static std::vector<float> pixels(FX &effect) {
    effect.advance_display();
    return capture_mean_channel<DEFAULT_W, DEFAULT_H>(effect);
  }

  /** @brief Compares full and segmented draws with frozen columns.
   * @param render Timed or independently frozen renderer.
   * @param name Diagnostic label.
   * @param moving Whether the frame has continuous motion. */
  template <typename Render>
  static void compare(Render render, const char *name, bool moving) {
    const auto actual = render(true, 1.0f, 0.0f, -1);
    hs_test::SeamCompareOptions options;
    options.bidirectional = true;
    options.require_motion = moving;
    options.widen_budget = [&](int x, float t, std::span<const float> expected,
                               float budget) {
      for (Direction direction : {Direction::AZIMUTH, Direction::MERIDIAN})
        for (float sign : {-1.0f, 1.0f}) {
          const auto displaced =
              render(false, t, Offset(sign * 0.2f, direction), -1);
          float axis_budget = 0.0f;
          for (int y = 0; y < DEFAULT_H; ++y) {
            const size_t i = y * DEFAULT_W + x;
            axis_budget += fabsf(displaced[i] - expected[i]);
          }
          budget = std::max(budget, axis_budget);
        }
      return budget;
    };
    const auto result = hs_test::seam_compare_render<DEFAULT_W, DEFAULT_H>(
        [&](bool timed, float fraction, float displacement) {
          return render(timed, fraction, displacement, -1);
        },
        name, options);
    HS_EXPECT_GT(result.energy, 0.01f);
    for (int segment = 0; segment < 8; ++segment) {
      const auto clipped = render(true, 1.0f, 0.0f, segment);
      const auto bounds = device_segment_clip<DEFAULT_W, DEFAULT_H>(segment);
      for (int y = bounds.y0; y < bounds.y1; ++y)
        for (int x = bounds.x0; x < bounds.x1; ++x)
          HS_EXPECT_NEAR(clipped[y * DEFAULT_W + x], actual[y * DEFAULT_W + x],
                         1e-5f);
    }
  }

  /** @brief Applies the device's segment clip.
   * @param effect Destination effect.
   * @param segment Segment number, or -1 for a full frame. */
  template <typename FX> static void clip(FX &effect, int segment) {
    if (segment < 0)
      return;
    const auto bounds = device_segment_clip<DEFAULT_W, DEFAULT_H>(segment);
    effect.set_clip(bounds.y0, bounds.y1, bounds.x0, bounds.x1);
  }

  /** @brief Evaluates a ring vertex independently of the production draw.
   * @param basis Ring basis.
   * @param i Material vertex index.
   * @param polar Colatitude in radians.
   * @return Unit direction. */
  static math::Vector vertex(const math::Basis &basis, int i, double polar) {
    const double angle = 2.0 * double(math::PI_F) * i / DEFAULT_W;
    return (basis.v * float(std::cos(polar)) +
            (basis.u * float(std::cos(angle)) +
             basis.w * float(std::sin(angle))) *
                float(std::sin(polar)))
        .normalized();
  }

  /** @brief Captures use two endpoint evaluations per distinct vertex.
   * @param vertices Distinct material vertices. */
  static void counts(size_t vertices) {
    HS_EXPECT_EQ(Spacetime::geometry_counters.endpoint_evaluations,
                 2u * vertices);
    HS_EXPECT_EQ(Spacetime::geometry_counters.midpoint_evaluations, 0u);
    HS_EXPECT_EQ(Spacetime::geometry_counters.column_draw_setups, 1u);
  }
};

} // namespace hs_test::effects_tests
