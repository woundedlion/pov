/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Pattern geometry, distance and coverage oracles.
 */
#pragma once

#include <algorithm>
#include <array>
#include <cmath>

#include <limits>

#include "core/render/sdf/framework.h"
#include "core/render/sdf/lattice_field.h"
#include "core/render/sdf/periodic_surface.h"
#include "core/render/ray/events.h"
#include "tests/test_harness.h"
#include "tests/test_fixture.h"

namespace hs_test::sdf_pattern_tests {

/** @brief Normal components agree with the distance derivative at a smooth point. */
template <typename Surface>
inline void check_distance_normal(const Surface &surface,
                                  const math::Vector &point) {
  constexpr float DELTA = 1e-4f;
  const auto derivative = [&](math::Vector offset) {
    return (surface.distance(point + offset) -
            surface.distance(point - offset)) /
           (2 * DELTA);
  };
  const math::Vector gradient{derivative({DELTA, 0, 0}),
                              derivative({0, DELTA, 0}),
                              derivative({0, 0, DELTA})};
  const math::Vector expected = gradient.normalized();
  const math::Vector actual = surface.normal(point);
  HS_EXPECT_NEAR(actual.x, expected.x, 3e-3f);
  HS_EXPECT_NEAR(actual.y, expected.y, 3e-3f);
  HS_EXPECT_NEAR(actual.z, expected.z, 3e-3f);
}

/** @brief Lattice distances use the world metric and fourth-axis coordinate. */
inline void test_lattice_world_metric_and_fourth_axis() {
  SDF::WireLattice<3> cubic;
  HS_EXPECT_TRUE(cubic.valid());
  HS_EXPECT_NEAR(cubic.distance({0.25f, 0.1f, 0.0f}), 0.05f, 1e-6f);
  HS_EXPECT_NEAR(cubic.distance({0.25f, 1e-5f, 0.0f}),
                 1e-5f - cubic.wire_radius, 1e-7f);
  HS_EXPECT_NEAR(cubic.distance({0.0f, 0.0f, 0.0f}), -cubic.wire_radius, 1e-7f);
  cubic.cell_size = 2.0f;
  cubic.wire_radius = 0.1f;
  cubic.origin = {{3.0f, -2.0f, 1.0f, 0.0f}};
  HS_EXPECT_NEAR(cubic.distance({3.5f, -1.8f, 1.0f}), 0.1f, 1e-6f);
  math::rotate_plane(cubic.rotation, 0, 1, 0.7f);
  HS_EXPECT_TRUE(cubic.valid());
  const math::Vec4 rotated = cubic.rotation.apply({{0.5f, 0.2f, 0.0f, 0.0f}});
  const math::Vector p{rotated[0] + 3.0f, rotated[1] - 2.0f, rotated[2] + 1.0f};
  HS_EXPECT_NEAR(cubic.distance(p), 0.1f, 1e-6f);
  HS_EXPECT_NEAR(cubic.normal(p).magnitude(), 1.0f, 1e-6f);
  check_distance_normal(cubic, p);
  cubic.rotation.m[0][0] *= 2.0f;
  HS_EXPECT_FALSE(cubic.valid());

  SDF::WireLattice<4> hypercubic;
  HS_EXPECT_NEAR(hypercubic.distance({{0.4f, 0.0f, 0.0f, 0.0f}}), -0.05f,
                 1e-7f);
  HS_EXPECT_NEAR(hypercubic.distance({{0.4f, 0.0f, 0.0f, 0.3f}}), 0.25f, 1e-6f);
  HS_EXPECT_NEAR(hypercubic.distance({{0.1f, 0.2f, 0.3f, 0.4f}}),
                 sqrtf(0.14f) - 0.05f, 1e-6f);
  HS_EXPECT_TRUE(hypercubic.capabilities().interior_clearance);
}

/** @brief Lattice distance matches the reference and its Lipschitz bound. */
inline void test_lattice_reference_and_lipschitz() {
  SDF::WireLattice<4> lattice;
  for (int sample = 0; sample < 180; ++sample) {
    math::Vec4 p;
    for (int d = 0; d < 4; ++d)
      p[d] = sinf(static_cast<float>(sample * (d + 1)) * 0.73f) * 2.0f;
    float best = 100.0f;
    for (int axis = 0; axis < 4; ++axis) {
      float squared = 0.0f;
      for (int d = 0; d < 4; ++d) {
        if (d == axis)
          continue;
        float nearest = 100.0f;
        for (int plane = -3; plane <= 3; ++plane)
          nearest = std::min(nearest, fabsf(p[d] - plane));
        squared += nearest * nearest;
      }
      best = std::min(best, sqrtf(squared));
    }
    HS_EXPECT_NEAR(lattice.distance(p), best - lattice.wire_radius, 1e-6f);
    math::Vec4 q = p;
    q[3] += 0.03f;
    HS_EXPECT_LE(fabsf(lattice.distance(p) - lattice.distance(q)), 0.030001f);
  }
}

/** @brief Framework distances, normals, features and plane events match its geometry. */
inline void test_framework_geometry_and_plane_streams() {
  const SDF::OctetFramework4 parity_geometry{};
  uint32_t parity_feature = 0;
  const float ordinary =
      parity_geometry.edge_query<false, true>({{0, 1, 0, 0}}, parity_feature);
  HS_EXPECT_GT(ordinary, 0.0f);
  for (float shift : {-0x1p25f, -0x1p24f, 0x1p24f, 0x1p25f})
    HS_EXPECT_EQ((parity_geometry.edge_query<false, true>({{shift, 1, 0, 0}},
                                                          parity_feature)),
                 ordinary);
  SDF::TriangularFramework framework;
  HS_EXPECT_TRUE(framework.valid());
  const float H = SDF::TriangularFramework::TRIANGLE_HEIGHT;
  HS_EXPECT_NEAR(framework.distance({0.5f, H, 0.37f}), -0.05f, 1e-6f);
  HS_EXPECT_NEAR(framework.distance({0.25f, 0.5f * H, 0.0f}), -0.05f, 1e-6f);
  HS_EXPECT_NEAR(framework.distance({0.5f, H / 3.0f, 0.5f}),
                 sqrtf(1.0f / 3.0f) - 0.05f, 1e-6f);
  HS_EXPECT_NEAR(framework.distance({0.5f, 0.0f, 0.3f}), 0.25f, 1e-6f);
  HS_EXPECT_EQ(framework.sample({0.5f, 0.0f, 0.3f}).feature, 0u);
  HS_EXPECT_EQ(framework.sample({0.5f, H, 0.37f}).feature, 3u);
  HS_EXPECT_NEAR(framework.distance({0.1f, 0.1f, 0.4f}), sqrtf(0.02f) - 0.05f,
                 1e-6f);
  HS_EXPECT_EQ(framework.sample({0.1f, 0.1f, 0.4f}).feature, 3u);
  const math::Vector P{0.23f, 0.19f, 0.17f};
  check_distance_normal(framework, P);
  HS_EXPECT_NEAR(framework.distance(P),
                 framework.distance(P + math::Vector{0.5f, H, 1.0f}), 1e-6f);
  const auto families = framework.plane_families();
  HS_EXPECT_NEAR(math::dot(families[0].normal, families[1].normal), 0.5f,
                 1e-6f);
  HS_EXPECT_NEAR(math::dot(families[1].normal, families[2].normal), -0.5f,
                 1e-6f);
  Raycast::Ray ray{{0.2f, 0.1f, 0.3f}, {0.0f, 0.0f, -1.0f}, {0.0f, 4.0f}};
  SDF::FrameworkEvents events(framework, ray);
  HS_EXPECT_FALSE(events.active(0));
  HS_EXPECT_FALSE(events.active(1));
  HS_EXPECT_FALSE(events.active(2));
  HS_EXPECT_TRUE(events.active(3));
  HS_EXPECT_NEAR(events.distance(3), 0.3f, 1e-6f);
  HS_EXPECT_FALSE(events.candidate(3).verified);
  events.advance(3);
  HS_EXPECT_NEAR(events.distance(3), 1.3f, 1e-6f);
  framework.origin = {2.0f, -1.0f, 0.7f};
  HS_EXPECT_NEAR(framework.distance(P + framework.origin),
                 SDF::TriangularFramework{}.distance(P), 1e-6f);
  framework.cell_size = 0.0f;
  HS_EXPECT_FALSE(framework.valid());
}

/** @brief Computes an independent octet segment distance. */
inline float octet_segment_reference(const math::Vector &p) {
  constexpr float HALF_CUBE = 0.7071067811865475f;
  const std::array<math::Vector, 6> DIRECTIONS{
      {{1, 1, 0}, {1, -1, 0}, {1, 0, 1}, {1, 0, -1}, {0, 1, 1}, {0, 1, -1}}};
  float best = INFINITY;
  for (int x = -2; x <= 2; ++x)
    for (int y = -2; y <= 2; ++y)
      for (int z = -2; z <= 2; ++z) {
        if ((x + y + z) % 2 != 0)
          continue;
        const math::Vector vertex =
            math::Vector{static_cast<float>(x), static_cast<float>(y),
                         static_cast<float>(z)} *
            HALF_CUBE;
        for (const auto &direction : DIRECTIONS) {
          const math::Vector edge = direction * HALF_CUBE;
          const float along =
              std::clamp(math::dot(p - vertex, edge), 0.0f, 1.0f);
          best = std::min(best, (p - vertex - edge * along).magnitude());
        }
      }
  return best;
}

/** @brief Octet geometry respects FCC translations and symmetries. */
inline void test_octet_fcc_geometry_and_symmetry() {
  SDF::OctetFramework octet;
  HS_EXPECT_TRUE(octet.valid());
  const auto planes = octet.plane_families();
  for (size_t i = 0; i < planes.size(); ++i) {
    HS_EXPECT_NEAR(planes[i].normal.magnitude(), 1.0f, 1e-6f);
    HS_EXPECT_NEAR(planes[i].spacing, sqrtf(2.0f / 3.0f), 1e-6f);
    for (size_t j = i + 1; j < planes.size(); ++j)
      HS_EXPECT_NEAR(math::dot(planes[i].normal, planes[j].normal),
                     -1.0f / 3.0f, 1e-6f);
  }
  constexpr float H = 0.7071067811865475f;
  for (int zero = 0; zero < 3; ++zero)
    for (int a : {-1, 1})
      for (int b : {-1, 1}) {
        const math::Vector end = zero == 0   ? math::Vector{0, a * H, b * H}
                                 : zero == 1 ? math::Vector{a * H, 0, b * H}
                                             : math::Vector{a * H, b * H, 0};
        HS_EXPECT_NEAR(end.magnitude(), octet.cell_size, 1e-6f);
        for (float fraction : {0.0f, 0.25f, 0.5f, 0.75f, 1.0f})
          HS_EXPECT_NEAR(octet.distance(end * fraction), -octet.wire_radius,
                         1e-6f);
      }
  check_distance_normal(octet, {0.23f, 0.19f, 0.17f});
  HS_EXPECT_NEAR(octet.distance({H, 0, 0}), 0.5f - octet.wire_radius, 1e-6f);
  HS_EXPECT_NEAR(octet.distance({H / 2, H / 2, H / 2}),
                 H / 2 - octet.wire_radius, 1e-6f);
  for (int i = 0; i < 100; ++i) {
    const math::Vector p{0.7f * sinf(i * 0.73f), 0.7f * cosf(i * 0.47f),
                         0.7f * sinf(i * 0.31f)};
    const float distance = octet.distance(p);
    HS_EXPECT_NEAR(distance, octet_segment_reference(p) - octet.wire_radius,
                   2e-6f);
    HS_EXPECT_NEAR(distance, octet.distance({p.z, p.x, p.y}), 1e-6f);
    HS_EXPECT_NEAR(distance, octet.distance({-p.x, p.y, p.z}), 1e-6f);
    HS_EXPECT_NEAR(distance, octet.distance(p + math::Vector{H, H, 0}), 1e-6f);
    HS_EXPECT_NEAR(octet.normal(p).magnitude(), 1.0f, 1e-6f);
    const math::Vector q = p + math::Vector{0.01f, -0.03f, 0.02f};
    HS_EXPECT_LE(fabsf(distance - octet.distance(q)),
                 (p - q).magnitude() + 1e-6f);
    SDF::OctetFramework scaled;
    scaled.cell_size *= 3;
    scaled.wire_radius *= 3;
    scaled.origin = {2, -3, 4};
    HS_EXPECT_NEAR(scaled.distance(p * 3 + scaled.origin), distance * 3, 3e-6f);
    for (size_t plane = 0; plane < planes.size(); ++plane) {
      const auto n = planes[plane].normal;
      const auto on_plane = p - n * math::dot(p, n);
      const auto sample =
          SDF::detail::reference::plane_sample(octet, plane, on_plane);
      HS_EXPECT_GE(sample.field + 2e-6f, octet.distance(on_plane));
      HS_EXPECT_FALSE(sample.boundary);
    }
  }
  HS_EXPECT_FALSE(octet.sample({H, 0, 0}).boundary);
  octet.cell_size = 0;
  HS_EXPECT_FALSE(octet.valid());
  octet.cell_size = 1;
  octet.wire_radius = NAN;
  HS_EXPECT_FALSE(octet.valid());
}

/** @brief Octet events preserve tie ordering and capacity limits. */
inline void test_octet_events_ties_and_limits() {
  const SDF::OctetFramework octet;
  const Raycast::Ray RAY{{0, 0, 0}, {1, 0, 0}, {0, 1.5f}};
  SDF::OctetEvents events(octet, RAY);
  Raycast::TraceLimits limits;
  size_t count = 0;
  const auto result = Raycast::trace_events(
      events, RAY.interval, limits, [&](const Raycast::Contribution &hit) {
        HS_EXPECT_NEAR(hit.t, static_cast<float>(count) * sqrtf(2.0f), 1e-6f);
        HS_EXPECT_EQ(hit.coverage, 1.0f);
        HS_EXPECT_FALSE(hit.verified);
        ++count;
        return true;
      });
  HS_EXPECT_EQ(result.status, Raycast::TraceStatus::RANGE_COMPLETE);
  HS_EXPECT_FALSE(result.has_surface);
  HS_EXPECT_EQ(result.counters.candidates, 6);
  HS_EXPECT_EQ(count, size_t{2});
  limits.max_candidates = 3;
  events = SDF::OctetEvents(octet, RAY);
  const auto limited = Raycast::trace_events(events, RAY.interval, limits,
                                             [](const auto &) { return true; });
  HS_EXPECT_EQ(limited.status, Raycast::TraceStatus::BUDGET_EXHAUSTED);
  HS_EXPECT_EQ(limited.counters.candidates, 3);
  HS_EXPECT_EQ(limited.counters.layers, 1);
  limits.max_candidates = 64;
  limits.max_layers = 1;
  events = SDF::OctetEvents(octet, RAY);
  const auto layers = Raycast::trace_events(events, RAY.interval, limits,
                                            [](const auto &) { return true; });
  HS_EXPECT_EQ(layers.status, Raycast::TraceStatus::BUDGET_EXHAUSTED);
  HS_EXPECT_EQ(layers.counters.layers, 1);
  const Raycast::Ray edge_ray{
      {0, 0, 0}, math::Vector{1, 1, 0}.normalized(), {0, 3}};
  SDF::OctetEvents edge_events(octet, edge_ray);
  HS_EXPECT_FALSE(edge_events.active(1));
  HS_EXPECT_FALSE(edge_events.active(2));
  edge_events.advance(0);
  HS_EXPECT_NEAR(edge_events.distance(0), 1.0f, 1e-6f);
  const Raycast::Ray oblique{
      {0.2f, -0.3f, 0.4f}, math::Vector{-1, 2, -3}.normalized(), {0.3f, 4}};
  SDF::OctetEvents slanted(octet, oblique, {0.05f, 0.1f});
  size_t slanted_hits = 0;
  float previous = oblique.interval.near;
  limits.max_layers = 32;
  const auto slanted_value = Raycast::trace_events(
      slanted, oblique.interval, limits, [&](const auto &hit) {
        ++slanted_hits;
        HS_EXPECT_GE(hit.t, previous);
        HS_EXPECT_GE(hit.coverage, 0.0f);
        HS_EXPECT_LE(hit.coverage, 1.0f);
        HS_EXPECT_FALSE(hit.verified);
        previous = hit.t;
        return true;
      });
  HS_EXPECT_EQ(slanted_value.status, Raycast::TraceStatus::RANGE_COMPLETE);
  HS_EXPECT_GT(slanted_hits, size_t{1});
}

/** @brief Octet struts have one angle correct coverage layer. */
inline void test_octet_struts_have_one_angle_correct_coverage_layer() {
  constexpr float H = 0.7071067811865475f;
  const std::array<math::Vector, 6> EDGES{{
      {H, H, 0},
      {H, -H, 0},
      {H, 0, H},
      {H, 0, -H},
      {0, H, H},
      {0, H, -H},
  }};
  for (const auto &edge : EDGES) {
    const math::Vector midpoint = edge * 0.5f;
    const math::Vector transverse = edge.x == 0   ? math::Vector{1, 0, 0}
                                    : edge.y == 0 ? math::Vector{0, 1, 0}
                                                  : math::Vector{0, 0, 1};
    const math::Vector binormal = math::cross(edge, transverse);
    for (float along : {0.0f, 0.75f, 8.0f}) {
      SDF::OctetFramework octet;
      octet.wire_radius = along > 1 ? 0.0005f : 0.05f;
      for (float angle : {-0.0001f, 0.0f, 0.0001f, 0.27f, 0.7853981634f, -1.1f})
        for (float sign : {-1.0f, 1.0f}) {
          const math::Vector direction =
              (transverse * cosf(angle) + binormal * sinf(angle) + edge * along)
                  .normalized() *
              sign;
          const math::Vector cross = math::cross(direction, edge);
          const math::Vector offset_direction = cross.normalized();
          for (float offset :
               {-1.5f, -1.05f, -0.9f, -0.4f, 0.0f, 0.4f, 0.9f, 1.05f, 1.5f})
            for (float aa : {0.0f, 1.0f}) {
              const Raycast::Ray ray{
                  midpoint + offset_direction * (offset * octet.wire_radius) -
                      direction * 0.2f,
                  direction,
                  {0, 0.4f}};
              const Raycast::Footprint footprint{aa * octet.wire_radius, 0.2f};
              const double cx =
                  double(direction.y) * edge.z - double(direction.z) * edge.y;
              const double cy =
                  double(direction.z) * edge.x - double(direction.x) * edge.z;
              const double cz =
                  double(direction.x) * edge.y - double(direction.y) * edge.x;
              const double distance =
                  fabs((double(ray.origin.x) - midpoint.x) * cx +
                       (double(ray.origin.y) - midpoint.y) * cy +
                       (double(ray.origin.z) - midpoint.z) * cz) /
                  sqrt(cx * cx + cy * cy + cz * cz);
              SDF::OctetEvents events(octet, ray, footprint);
              size_t count = 0;
              const auto result = Raycast::trace_events(
                  events, ray.interval, {}, [&](const auto &hit) {
                    const float width = footprint.at(hit.t);
                    const double expected =
                        width > 0
                            ? std::clamp(0.5 - (distance - octet.wire_radius) /
                                                   width,
                                         0.0, 1.0)
                            : 1.0f;
                    // Plane-coordinate rounding is amplified by the AA width.
                    const double tolerance =
                        width > 0
                            ? 2e-4 + std::numeric_limits<float>::epsilon() *
                                         octet.cell_size / width
                            : 2e-4;
                    HS_EXPECT_NEAR(hit.coverage, expected, tolerance);
                    HS_EXPECT_FALSE(hit.verified);
                    ++count;
                    return true;
                  });
              HS_EXPECT_EQ(result.status, Raycast::TraceStatus::RANGE_COMPLETE);
              const bool visible = fabsf(offset) < (aa > 0 ? 1.1f : 1.0f);
              HS_EXPECT_EQ(count, visible ? size_t{1} : size_t{0});
            }
        }
    }
  }
}

/** @brief Computes an independent four-dimensional octet segment distance. */
inline float octet4_segment_reference(const math::Vec4 &p) {
  constexpr float H = SDF::OctetFramework4::HALF_CUBE;
  float best = INFINITY;
  for (int x = -2; x <= 2; ++x)
    for (int y = -2; y <= 2; ++y)
      for (int z = -2; z <= 2; ++z)
        for (int w = -2; w <= 2; ++w) {
          if ((x + y + z + w) % 2 != 0)
            continue;
          const math::Vec4 vertex{{x * H, y * H, z * H, w * H}};
          for (int i = 0; i < 4; ++i)
            for (int j = i + 1; j < 4; ++j)
              for (int sign : {-1, 1}) {
                const float along = std::clamp(
                    H * (p[i] - vertex[i] + sign * (p[j] - vertex[j])), 0.0f,
                    1.0f);
                float squared = 0.0f;
                for (int k = 0; k < 4; ++k) {
                  const float d = p[k] - vertex[k] -
                                  (k == i   ? H * along
                                   : k == j ? sign * H * along
                                            : 0.0f);
                  squared += d * d;
                }
                best = std::min(best, sqrtf(squared));
              }
        }
  return best;
}

/** @brief Computes a nearest 4D octet edge offset and all tied features. */
template <bool Normalized = false>
inline math::Vec4 octet4_offset_reference(const SDF::OctetFramework4 &geometry,
                                          const math::Vec4 &p,
                                          std::array<bool, 12> &nearest) {
  const float scale =
      Normalized ? 1.0f : SDF::OctetFramework4::HALF_CUBE * geometry.cell_size;
  const float inverse_scale = 1.0f / scale;
  math::Vec4 q, rounded, residual, result;
  for (int i = 0; i < 4; ++i) {
    q[i] = Normalized ? p[i] : (p[i] - geometry.origin[i]) * inverse_scale;
    rounded[i] = roundf(q[i]);
    residual[i] = q[i] - rounded[i];
  }
  float best = INFINITY;
  uint32_t pair = 0;
  std::array<float, 12> distances_squared{};
  for (int i = 0; i < 4; ++i)
    for (int j = i + 1; j < 4; ++j)
      for (int sign : {-1, 1}) {
        const float u = q[i] - sign * q[j];
        const float plane = roundf(u);
        float along = u - plane;
        float parity = plane;
        float squared = 0.0f;
        float flip_cost = 0.5f - fabsf(along);
        int flip_axis = -1;
        math::Vec4 offset = residual;
        for (int k = 0; k < 4; ++k) {
          if (k == i || k == j)
            continue;
          parity += rounded[k];
          squared += residual[k] * residual[k];
          const float cost = 1.0f - 2.0f * fabsf(residual[k]);
          if (cost < flip_cost) {
            flip_cost = cost;
            flip_axis = k;
          }
        }
        squared += 0.5f * along * along;
        // D4 requires an even sum of the line invariant and fixed coordinates.
        if (fabsf(parity - 2.0f * roundf(parity * 0.5f)) > 0.5f) {
          squared += flip_cost;
          if (flip_axis < 0)
            along -= copysignf(1.0f, along);
          else
            offset[flip_axis] -= copysignf(1.0f, offset[flip_axis]);
        }
        if (squared < best) {
          best = squared;
          offset[i] = 0.5f * along;
          offset[j] = -0.5f * sign * along;
          for (int k = 0; k < 4; ++k)
            result[k] = offset[k] * scale;
        }
        distances_squared[pair++] = squared;
      }
  constexpr float ROUNDING = 4 * std::numeric_limits<float>::epsilon();
  for (size_t i = 0; i < nearest.size(); ++i)
    nearest[i] = distances_squared[i] <= best + ROUNDING;
  return result;
}

/** @brief Tests strut membership in lattice units. */
inline bool octet4_on_strut(math::Vec4 point, uint32_t feature) {
  uint32_t pair = 0;
  for (int i = 0; i < 4; ++i)
    for (int j = i + 1; j < 4; ++j, ++pair) {
      if (feature / 2 != pair)
        continue;
      // Slide along the strut to the lattice vertex with coordinate j zero.
      point[i] -= (feature & 1u) ? point[j] : -point[j];
      point[j] = 0.0f;
      float sum = 0.0f;
      for (int k = 0; k < 4; ++k) {
        const float rounded = roundf(point[k]);
        if (fabsf(point[k] - rounded) > 4e-6f)
          return false;
        sum += rounded;
      }
      return fmodf(sum, 2.0f) == 0.0f;
    }
  return false;
}

/** @brief Four-dimensional octet edges preserve parity and symmetry. */
inline void test_octet4_edges_parity_and_symmetry() {
  SDF::OctetFramework4 octet;
  HS_EXPECT_TRUE(octet.valid());
  constexpr float H = SDF::OctetFramework4::HALF_CUBE;
  for (int i = 0; i < 4; ++i)
    for (int j = i + 1; j < 4; ++j)
      for (int sign_i : {-1, 1})
        for (int sign_j : {-1, 1}) {
          math::Vec4 edge;
          edge[i] = sign_i * H;
          edge[j] = sign_j * H;
          HS_EXPECT_NEAR(math::magnitude(edge), octet.cell_size, 1e-6f);
          for (float fraction : {0.0f, 0.25f, 0.5f, 0.75f, 1.0f}) {
            math::Vec4 p;
            for (int k = 0; k < 4; ++k)
              p[k] = edge[k] * fraction;
            HS_EXPECT_NEAR(octet.distance(p), -octet.wire_radius, 1e-6f);
          }
        }
  HS_EXPECT_NEAR(octet.distance({{H, 0, 0, 0}}), 0.5f - octet.wire_radius,
                 1e-6f);
  HS_EXPECT_NEAR(octet.distance({{0, 0, 0, 0.3f}}),
                 0.3f * H - octet.wire_radius, 1e-6f);
  HS_EXPECT_GT(octet.distance({{H / 2, H / 2, H / 2, H / 2}}), 0.4f);
  for (int sample = 0; sample < 80; ++sample) {
    math::Vec4 p;
    for (int i = 0; i < 4; ++i)
      p[i] = 0.7f * sinf(sample * (i + 1) * 0.47f + 0.13f);
    const float distance = octet.distance(p);
    HS_EXPECT_NEAR(distance, octet4_segment_reference(p) - octet.wire_radius,
                   2e-6f);
    HS_EXPECT_NEAR(distance, octet.distance({{p[3], -p[2], p[1], p[0]}}),
                   1e-6f);
    auto moved = p;
    moved[0] += H;
    moved[3] -= H;
    HS_EXPECT_NEAR(distance, octet.distance(moved), 1e-6f);
    auto nearby = p;
    nearby[3] += 0.023f;
    HS_EXPECT_LE(fabsf(distance - octet.distance(nearby)), 0.023001f);
    HS_EXPECT_NEAR(math::magnitude(octet.normal(p)), 1.0f, 1e-6f);
    auto scaled = octet;
    scaled.cell_size *= 2.5f;
    scaled.wire_radius *= 2.5f;
    scaled.origin = {{2, -1, 3, -4}};
    math::Vec4 placed;
    for (int i = 0; i < 4; ++i)
      placed[i] = scaled.origin[i] + 2.5f * p[i];
    HS_EXPECT_NEAR(scaled.distance(placed), distance * 2.5f, 3e-6f);
    const auto query = octet.sample(p);
    HS_EXPECT_NEAR(query.clearance, fabsf(distance), 1e-6f);
    HS_EXPECT_LT(query.feature, uint32_t{12});
  }
  for (const auto &plane : octet.plane_families()) {
    HS_EXPECT_NEAR(math::magnitude(plane.normal), 1.0f, 1e-6f);
    HS_EXPECT_NEAR(plane.spacing, H, 1e-6f);
  }
  const math::Vec4 POINT{{0.23f, 0.19f, 0.17f, 0.31f}};
  const auto normal = octet.normal(POINT);
  math::Vec4 derivative;
  constexpr float DELTA = 1e-4f;
  float squared = 0;
  for (int axis = 0; axis < 4; ++axis) {
    auto plus = POINT, minus = POINT;
    plus[axis] += DELTA;
    minus[axis] -= DELTA;
    derivative[axis] =
        (octet.distance(plus) - octet.distance(minus)) / (2 * DELTA);
    squared += derivative[axis] * derivative[axis];
  }
  for (int axis = 0; axis < 4; ++axis)
    HS_EXPECT_NEAR(normal[axis], derivative[axis] / sqrtf(squared), 3e-3f);
  octet.origin[3] = INFINITY;
  HS_EXPECT_FALSE(octet.valid());
}

/** @brief Octet4 nearest edge matches line search. */
inline void test_octet4_nearest_edge_matches_line_search() {
  SDF::OctetFramework4 geometry;
  const auto verify = [&]<bool Normalized>(const math::Vec4 &point) {
    std::array<bool, 12> nearest{};
    uint32_t feature;
    uint32_t sample_feature;
    const auto expected =
        octet4_offset_reference<Normalized>(geometry, point, nearest);
    const auto offset = geometry.edge_query<true, Normalized>(point, feature);
    const float distance =
        geometry.edge_query<false, Normalized>(point, sample_feature);
    HS_EXPECT_NEAR(math::magnitude(offset), math::magnitude(expected), 4e-6f);
    HS_EXPECT_NEAR(distance, math::magnitude(expected), 4e-6f);
    HS_EXPECT_EQ(sample_feature, feature);
    HS_EXPECT_TRUE(feature < nearest.size() && nearest[feature]);
    math::Vec4 foot;
    for (int axis = 0; axis < 4; ++axis) {
      foot[axis] = point[axis] - offset[axis];
      if constexpr (!Normalized)
        foot[axis] = (foot[axis] - geometry.origin[axis]) /
                     (SDF::OctetFramework4::HALF_CUBE * geometry.cell_size);
    }
    HS_EXPECT_TRUE(octet4_on_strut(foot, feature));
    if (std::count(nearest.begin(), nearest.end(), true) == 1)
      for (int axis = 0; axis < 4; ++axis)
        HS_EXPECT_NEAR(offset[axis], expected[axis], Normalized ? 0.0f : 4e-6f);
  };
  for (int x = -8; x <= 8; ++x)
    for (int y = -8; y <= 8; ++y)
      for (int z = -8; z <= 8; ++z)
        for (int w = -8; w <= 8; ++w)
          verify.template operator()<true>(
              {{x * 0.125f, y * 0.125f, z * 0.125f, w * 0.125f}});
  hs::Pcg32 random{0x19770425};
  for (int sample = 0; sample < 10000; ++sample) {
    math::Vec4 point;
    for (int axis = 0; axis < 4; ++axis) {
      point[axis] = rand_uniform(random, -10.0f, 10.0f);
    }
    verify.template operator()<false>(point);
  }
}

/** @brief Octet4 scalar distance matches offset. */
inline void test_octet4_scalar_distance_matches_offset() {
  for (float cell_size : {0.0001f, 0.25f, 1.0f, 17.0f, 10000.0f}) {
    SDF::OctetFramework4 geometry;
    geometry.cell_size = cell_size;
    geometry.wire_radius = 0.05f * cell_size;
    geometry.origin = {
        {2.0f * cell_size, -cell_size, 0.5f * cell_size, -0.25f * cell_size}};
    const float scale = SDF::OctetFramework4::HALF_CUBE * cell_size;
    for (int axis = 0; axis < 4; ++axis)
      for (float boundary : {-1.0f, -0.5f, -0.0f, 0.0f, nextafterf(0.5f, 0.0f),
                             0.5f, nextafterf(0.5f, 1.0f), 1.0f})
        for (float parity : {0.0f, 1.0f}) {
          math::Vec4 point{{boundary, -boundary, 0.5f, -0.5f}};
          point[axis] += parity;
          for (int k = 0; k < 4; ++k)
            point[k] = geometry.origin[k] + point[k] * scale;
          uint32_t feature;
          const auto offset = geometry.edge_offset(point, feature);
          const auto sample = geometry.sample(point);
          HS_EXPECT_NEAR(sample.field,
                         math::magnitude(offset) - geometry.wire_radius,
                         2e-6f * cell_size);
          HS_EXPECT_EQ(sample.feature, feature);
          HS_EXPECT_EQ(sample.field, geometry.distance(point));
          HS_EXPECT_EQ(sample.clearance, fabsf(sample.field));
        }
  }
}

/** @brief Four-dimensional vector for the double-precision strut oracle. */
using StrutVector = std::array<double, 4>;

/** @brief Dot product for the double-precision strut oracle. */
inline double strut_dot(const StrutVector &a, const StrutVector &b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
}

/** @brief Signed diagonal normal of one D4 family. */
inline StrutVector strut_normal(size_t family) {
  return {1.0, (family & 1) ? -1.0 : 1.0, (family & 2) ? -1.0 : 1.0,
          (family & 4) ? -1.0 : 1.0};
}

/** @brief A D4 strut class in the ray/line oracle. */
struct OracleStrut {
  StrutVector u;    ///< Four-dimensional unit direction.
  uint32_t feature; ///< Packed axis pair and sign.
};

/** @brief Assigns each strut to the fastest orthogonal family. */
inline std::array<int, 12>
strut_owners(const StrutVector &direction,
             const std::array<OracleStrut, 12> &classes) {
  std::array<int, 12> owner;
  for (size_t c = 0; c < classes.size(); ++c) {
    double best = -1.0;
    for (size_t family = 0; family < 8; ++family) {
      if (fabs(strut_dot(strut_normal(family), classes[c].u)) > 1e-9)
        continue;
      const double speed = fabs(strut_dot(strut_normal(family), direction));
      if (speed > best) {
        best = speed;
        owner[c] = static_cast<int>(family);
      }
    }
  }
  return owner;
}

/** @brief Squared distance between a ray and the nearest eligible lattice strut. */
inline double ray_strut_distance_squared(const StrutVector &q,
                                         const StrutVector &direction,
                                         const StrutVector &normal,
                                         double plane,
                                         const StrutVector &strut) {
  double nearest = INFINITY;
  StrutVector vertex{};
  for (int a = -2; a <= 2; ++a)
    for (int b = -2; b <= 2; ++b)
      for (int e = -2; e <= 2; ++e)
        for (int g = -2; g <= 2; ++g) {
          const StrutVector v{std::floor(q[0]) + a, std::floor(q[1]) + b,
                              std::floor(q[2]) + e, std::floor(q[3]) + g};
          const double sum = v[0] + v[1] + v[2] + v[3];
          if (std::fmod(fabs(sum), 2.0) != 0.0 ||
              fabs(strut_dot(normal, v) - plane) > 0.5)
            continue;
          StrutVector w;
          for (int k = 0; k < 4; ++k)
            w[k] = q[k] - v[k];
          const double along = strut_dot(w, strut);
          double squared = 0.0;
          for (int k = 0; k < 4; ++k)
            squared += (w[k] - along * strut[k]) * (w[k] - along * strut[k]);
          if (squared < nearest) {
            nearest = squared;
            vertex = v;
          }
        }
  StrutVector w, across;
  const double ud = strut_dot(strut, direction);
  for (int k = 0; k < 4; ++k) {
    w[k] = q[k] - vertex[k];
    across[k] = strut[k] - ud * direction[k];
  }
  const double across_value = sqrt(strut_dot(across, across));
  for (int k = 0; k < 4; ++k)
    across[k] /= across_value;
  const double wd = strut_dot(w, direction);
  const double wa = strut_dot(w, across);
  double distance2 = 0.0;
  for (int k = 0; k < 4; ++k) {
    const double r = w[k] - wd * direction[k] - wa * across[k];
    distance2 += r * r;
  }
  return distance2;
}

/**
 * @brief Owned D4 strut coverage matches an independent ray/line oracle.
 * @details The oracle assigns each strut class to the family with the largest
 * |normal . direction|.
 */
inline void test_octet4_owned_struts_match_ray_line_oracle() {
  {
    constexpr float Q = .25f * SDF::OctetFramework4::HALF_CUBE;
    const math::Vec4 near_parallel{{.70710683f, .70710683f, .0001f, .0001f}};
    const SDF::OctetEvents4 events({}, {{Q, Q, 0, 0}}, near_parallel, {0, 1});
    constexpr size_t XY_OWNER = 7;
    HS_EXPECT_TRUE(events.active(XY_OWNER));
    const auto hit = events.candidate(XY_OWNER);
    HS_EXPECT_EQ(hit.t, 0.0f);
    HS_EXPECT_EQ(hit.coverage, 1.0f);
    HS_EXPECT_EQ(hit.feature, 1u);
  }

  std::array<OracleStrut, 12> classes;
  uint32_t pair = 0;
  for (int i = 0; i < 4; ++i)
    for (int j = i + 1; j < 4; ++j, ++pair)
      for (int s : {-1, 1}) {
        StrutVector u{};
        u[i] = 0.70710678118654752;
        u[j] = s * 0.70710678118654752;
        classes[2 * pair + (s > 0)] = {u, 2 * pair + (s > 0)};
      }
  hs::Pcg32 random{0x2545f491u};
  size_t covered = 0;
  size_t odd = 0;
  std::array<size_t, 12> by_class{};
  for (float cell_size : {0.125f, 1.0f, 8.0f})
    for (int ray = 0; ray < 120; ++ray) {
      SDF::OctetFramework4 geometry;
      geometry.cell_size = cell_size;
      geometry.wire_radius = 0.06f * cell_size;
      geometry.origin = {{0.3f * cell_size, -1.1f * cell_size, 0.7f * cell_size,
                          2.4f * cell_size}};
      math::Vec4 direction;
      float length2 = 0.0f;
      for (int k = 0; k < 4; ++k) {
        direction[k] = rand_uniform(random, -1.0f, 1.0f);
        length2 += direction[k] * direction[k];
      }
      math::Vec4 origin;
      for (int k = 0; k < 4; ++k) {
        direction[k] /= sqrtf(length2);
        const float offset = rand_uniform(random, -1.0f, 1.0f);
        origin[k] = geometry.origin[k] + 3.0f * cell_size * offset;
      }
      const float near = static_cast<float>(ray % 3) * 0.37f * cell_size;
      const Raycast::Interval interval{near, near + 6.0f * cell_size};
      const Raycast::Footprint footprint{ray % 4 == 0 ? 0.0f : 0.01f,
                                         cell_size};
      SDF::OctetEvents4 events(geometry, origin, direction, interval,
                               footprint);
      const StrutVector d{direction[0], direction[1], direction[2],
                          direction[3]};
      const double scale =
          static_cast<double>(SDF::OctetFramework4::HALF_CUBE) * cell_size;

      const auto owner = strut_owners(d, classes);
      size_t active = 0;
      for (size_t family = 0; family < 8; ++family) {
        bool owns = false;
        for (int c : owner)
          owns = owns || c == static_cast<int>(family);
        HS_EXPECT_EQ(events.active(family), owns);
        active += events.active(family);
      }
      HS_EXPECT_LE(active, SDF::OctetEvents4::OWNER_CAPACITY);

      for (size_t family = 0; family < 8; ++family)
        for (int crossing = 0; crossing < 16 && events.active(family) &&
                               events.distance(family) <= interval.far;
             ++crossing) {
          const float t = events.distance(family);
          StrutVector q;
          for (int k = 0; k < 4; ++k)
            q[k] = (static_cast<double>(origin[k]) + d[k] * t -
                    geometry.origin[k]) /
                   scale;
          const StrutVector normal = strut_normal(family);
          const double plane = strut_dot(normal, q);
          HS_EXPECT_NEAR(0.5 * plane, std::round(0.5 * plane), 1e-3);
          double best = INFINITY;
          uint32_t feature = 0;
          for (size_t c = 0; c < classes.size(); ++c) {
            if (owner[c] != static_cast<int>(family))
              continue;
            const double distance2 =
                ray_strut_distance_squared(q, d, normal, plane, classes[c].u);
            if (distance2 < best) {
              best = distance2;
              feature = classes[c].feature;
            }
          }
          const double field = scale * sqrt(best) - geometry.wire_radius;
          const double width = footprint.at(t);
          const double expected =
              width > 0.0 ? std::clamp(0.5 - field / width, 0.0, 1.0)
                          : (field <= 0.0 ? 1.0 : 0.0);
          const auto actual = events.candidate(family);
          HS_EXPECT_EQ(actual.t, t);
          HS_EXPECT_NEAR(actual.coverage, expected, 2e-3);
          if (expected > 0.01) {
            HS_EXPECT_EQ(actual.feature, feature);
            ++covered;
            ++by_class[feature];
            double parity = 0.0;
            for (int k = 0; k < 4; ++k)
              parity += std::round(q[k]);
            odd += std::fmod(fabs(parity), 2.0) != 0.0;
          }
          events.advance(family);
        }
    }
  HS_EXPECT_GT(covered, size_t{0});
  HS_EXPECT_GT(odd, size_t{0});
  for (size_t count : by_class)
    HS_EXPECT_GT(count, size_t{0});
  std::printf("  octet4 extracted covered=%zu odd=%zu classes", covered, odd);
  for (size_t count : by_class)
    std::printf(" %zu", count);
  std::printf("\n");
}

/** @brief Ambient octet events remain ordered and within capacity. */
inline void test_octet4_ambient_events_and_limits() {
  const SDF::OctetFramework4 octet;
  const Raycast::Interval INTERVAL{0, 1.5f};
  const math::Vec4 ORIGIN{};
  const math::Vec4 DIRECTION{{0, 0, 0, 1}};
  SDF::OctetEvents4 events(octet, ORIGIN, DIRECTION, INTERVAL);
  Raycast::TraceLimits limits;
  size_t count = 0;
  const auto result =
      Raycast::trace_events(events, INTERVAL, limits, [&](const auto &hit) {
        HS_EXPECT_NEAR(hit.t, count * sqrtf(2.0f), 1e-6f);
        HS_EXPECT_EQ(hit.coverage, 1.0f);
        HS_EXPECT_FALSE(hit.verified);
        ++count;
        return true;
      });
  HS_EXPECT_EQ(result.status, Raycast::TraceStatus::RANGE_COMPLETE);
  HS_EXPECT_EQ(result.counters.candidates, 8);
  HS_EXPECT_EQ(count, size_t{2});
  HS_EXPECT_FALSE(result.has_surface);
  for (const float cell : {0x1p29f, 0x1p31f}) {
    const float offset = cell * SDF::OctetFramework4::HALF_CUBE;
    SDF::OctetEvents4 translated(octet, {{offset, offset, offset, offset}},
                                 DIRECTION, INTERVAL);
    SDF::OctetEvents4 base(octet, ORIGIN, DIRECTION, INTERVAL);
    for (size_t family = 0; family < SDF::OctetEvents4::STREAM_COUNT;
         ++family) {
      if (!base.active(family))
        continue;
      HS_EXPECT_TRUE(translated.active(family));
      uint32_t original_feature = 0, translated_feature = 0;
      HS_EXPECT_EQ(translated.coverage(family, 0.0f, translated_feature),
                   base.coverage(family, 0.0f, original_feature));
      HS_EXPECT_EQ(translated_feature, original_feature);
    }
  }
  SDF::OctetEvents4 limited(octet, ORIGIN, DIRECTION, INTERVAL);
  limits.max_candidates = 3;
  const auto limited_value = Raycast::trace_events(
      limited, INTERVAL, limits, [](const auto &) { return true; });
  HS_EXPECT_EQ(limited_value.status, Raycast::TraceStatus::BUDGET_EXHAUSTED);
  HS_EXPECT_EQ(limited_value.counters.candidates, 3);
  HS_EXPECT_EQ(limited_value.counters.layers, 1);
  const math::Vec4 START{{0, 0, 0, 0.2f}};
  const math::Vec4 BACKWARD{{0, 0, 0, -1}};
  SDF::OctetEvents4 returning(octet, START, BACKWARD, {0.1f, 0.3f});
  size_t owners = 0;
  for (size_t i = 0; i < SDF::OctetEvents4::STREAM_COUNT; ++i) {
    if (!returning.active(i))
      continue;
    ++owners;
    HS_EXPECT_NEAR(returning.distance(i), 0.2f, 1e-6f);
    HS_EXPECT_EQ(returning.candidate(i).coverage, 1.0f);
  }
  HS_EXPECT_EQ(owners, SDF::OctetEvents4::OWNER_CAPACITY);
  constexpr float H = SDF::OctetFramework4::HALF_CUBE;
  SDF::OctetEvents4 edge(octet, ORIGIN, {{H, H, 0, 0}}, INTERVAL);
  for (size_t i = 0; i < SDF::OctetEvents4::STREAM_COUNT; ++i)
    HS_EXPECT_EQ(edge.active(i), i == 0 || i == 2 || i == 4);
}

/** @brief Checks periodic field gradients, clearance and lattice repetition. */
template <typename Surface> void check_periodic_surface() {
  Surface surface;
  surface.period = 2.3f;
  surface.iso = 0.27f;
  HS_EXPECT_TRUE(surface.valid());
  HS_EXPECT_TRUE(surface.capabilities().interior_clearance);
  constexpr float DELTA = 0.0003f;
  for (int i = 0; i < 90; ++i) {
    const math::Vector p{0.073f * i, sinf(i * 0.7f), cosf(i * 0.4f)};
    const math::Vector g = surface.gradient(p);
    HS_EXPECT_LE(g.magnitude(), surface.lipschitz() + 1e-5f);
    HS_EXPECT_NEAR(g.x,
                   (surface.field(p + math::Vector{DELTA, 0.0f, 0.0f}) -
                    surface.field(p - math::Vector{DELTA, 0.0f, 0.0f})) /
                       (2.0f * DELTA),
                   0.012f);
    HS_EXPECT_NEAR(g.y,
                   (surface.field(p + math::Vector{0.0f, DELTA, 0.0f}) -
                    surface.field(p - math::Vector{0.0f, DELTA, 0.0f})) /
                       (2.0f * DELTA),
                   0.012f);
    HS_EXPECT_NEAR(g.z,
                   (surface.field(p + math::Vector{0.0f, 0.0f, DELTA}) -
                    surface.field(p - math::Vector{0.0f, 0.0f, DELTA})) /
                       (2.0f * DELTA),
                   0.012f);
    HS_EXPECT_NEAR(surface.field(p),
                   surface.field(p + math::Vector{surface.period, 0.0f, 0.0f}),
                   1e-5f);
    const math::Vector q = p + math::Vector{0.11f, -0.03f, 0.07f};
    HS_EXPECT_LE(fabsf(surface.distance(p) - surface.distance(q)),
                 (p - q).magnitude() + 1e-6f);
    const auto sample = surface.sample(p);
    HS_EXPECT_NEAR(sample.clearance, fabsf(surface.distance(p)), 1e-7f);
    Surface scaled = surface;
    scaled.period *= 3.0f;
    HS_EXPECT_NEAR(scaled.distance(p * 3.0f), surface.distance(p) * 3.0f,
                   3e-6f);
    Surface placed = surface;
    placed.origin = {3.0f, -5.0f, 7.0f};
    HS_EXPECT_NEAR(placed.distance(p + placed.origin), surface.distance(p),
                   2e-6f);
  }
  surface.period = 0.0f;
  HS_EXPECT_FALSE(surface.valid());
}

/** @brief Periodic surface distances and gradients respect their bounds. */
inline void test_periodic_surface_bounds_and_gradients() {
  check_periodic_surface<SDF::CosineSurface>();
  check_periodic_surface<SDF::GyroidSurface>();
  SDF::CosineSurface cosine;
  HS_EXPECT_NEAR(cosine.field({0.0f, 0.0f, 0.0f}), 3.0f, 1e-6f);
  HS_EXPECT_NEAR(cosine.field({0.5f, 0.5f, 0.5f}), -3.0f, 1e-6f);
  HS_EXPECT_EQ(cosine.normal({0.0f, 0.0f, 0.0f}).magnitude(), 0.0f);
  HS_EXPECT_NEAR(cosine.gradient({0.25f, 0.25f, 0.25f}).magnitude(),
                 cosine.lipschitz(), 1e-5f);
  SDF::GyroidSurface gyroid;
  HS_EXPECT_NEAR(gyroid.gradient({0.0f, 0.0f, 0.0f}).magnitude(),
                 gyroid.lipschitz(), 1e-5f);
  HS_EXPECT_EQ(gyroid.field({0.0f, 0.0f, 0.0f}), 0.0f);
  HS_EXPECT_TRUE(gyroid.sample({0.0f, 0.0f, 0.0f}).boundary);
  const auto unit_normal = gyroid.normal({});
  gyroid.period = 1e-20f;
  HS_EXPECT_TRUE(gyroid.valid());
  HS_EXPECT_NEAR(gyroid.normal({}).magnitude(), 1.0f, 1e-6f);
  HS_EXPECT_NEAR(math::distance_between(gyroid.normal({}), unit_normal), 0.0f,
                 1e-6f);
}

/** @brief Runs sdf pattern tests. */
inline int run_sdf_pattern_tests() {
  hs_test::ModuleFixture fixture("sdf_patterns");
  HS_RUN(test_lattice_world_metric_and_fourth_axis);
  HS_RUN(test_lattice_reference_and_lipschitz);
  HS_RUN(test_framework_geometry_and_plane_streams);
  HS_RUN(test_octet_fcc_geometry_and_symmetry);
  HS_RUN(test_octet_events_ties_and_limits);
  HS_RUN(test_octet_struts_have_one_angle_correct_coverage_layer);
  HS_RUN(test_octet4_edges_parity_and_symmetry);
  HS_RUN(test_octet4_nearest_edge_matches_line_search);
  HS_RUN(test_octet4_scalar_distance_matches_offset);
  HS_RUN(test_octet4_owned_struts_match_ray_line_oracle);
  HS_RUN(test_octet4_ambient_events_and_limits);
  HS_RUN(test_periodic_surface_bounds_and_gradients);
  return fixture.result();
}

} // namespace hs_test::sdf_pattern_tests
