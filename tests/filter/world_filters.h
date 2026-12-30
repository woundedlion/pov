/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief World filters test cases and fixtures. */

#include "core/math/scalar_kernels.h"
#include "core/render/pipeline_ref.h"
#include "tests/filter/context.h"
#include <numbers>

namespace hs_test::filter_tests {

/// Selected-copy base for replication trait checks.
using CopyBase = Filter::World::SelectedCopy<Filter::World::Replicate<32>>;
static_assert(!std::is_default_constructible_v<CopyBase>);
static_assert(!std::is_copy_constructible_v<CopyBase>);
static_assert(!std::is_copy_assignable_v<CopyBase>);
static_assert(std::is_copy_constructible_v<Filter::World::Replicate<32>>);
static_assert(std::is_copy_assignable_v<Filter::World::Replicate<32>>);
static_assert(std::is_copy_constructible_v<Filter::World::VertexReplicate<4>>);
static_assert(std::is_copy_assignable_v<Filter::World::VertexReplicate<4>>);

// ============================================================================
// World filters — taps, cull routing, Mobius parity and state binding
// ============================================================================

/**
 * @brief One tap emitted by a World filter.
 */
struct Tap3D {
  math::Vector v; /**< Emitted world-space position. */
  Pixel c;        /**< Emitted colour. */
  /** Emitted sample age. */
  float age, alpha; /**< Emitted opacity. */
};

static_assert(std::is_constructible_v<Filter::World::Mobius,
                                      const Render::MobiusPlacement &>);
static_assert(
    !std::is_constructible_v<Filter::World::Mobius, Render::MobiusPlacement>);
static_assert(!std::is_constructible_v<Filter::World::Mobius,
                                       const math::MobiusParams &>);
static_assert(std::is_constructible_v<Render::MobiusPlacement,
                                      const math::MobiusParams &>);
static_assert(
    !std::is_constructible_v<Render::MobiusPlacement, math::MobiusParams>);
static_assert(std::is_constructible_v<Filter::World::Orient,
                                      const math::Orientation<> &>);
static_assert(
    !std::is_constructible_v<Filter::World::Orient, math::Orientation<>>);
static_assert(std::is_constructible_v<Filter::World::OrientSlice,
                                      std::array<math::Orientation<>, 2> &,
                                      const math::Vector &>);
static_assert(std::is_constructible_v<Filter::World::OrientSlice,
                                      std::span<const math::Orientation<>>,
                                      const math::Vector &>);
static_assert(std::is_constructible_v<Filter::World::OrientSlice,
                                      std::span<math::Orientation<>, 2>,
                                      const math::Vector &>);
static_assert(!std::is_constructible_v<Filter::World::OrientSlice,
                                       std::array<math::Orientation<>, 2>,
                                       const math::Vector &>);
static_assert(!std::is_constructible_v<Filter::World::OrientSlice,
                                       const std::array<math::Orientation<>, 2>,
                                       const math::Vector &>);

/**
 * @brief Verifies Hole masks a spherical cap: outside the radius the point
 *        passes through untouched; inside, alpha is scaled by
 *        quintic_kernel(d/r) and the very center emits nothing at all.
 */
inline void test_world_hole_masks_cap() {
  Filter::World::Hole hole(math::Vector(0, 1, 0),
                           0.5f); // cap at +Y, radius 0.5 rad

  // Far point (south pole) is well outside -> verbatim passthrough.
  int n = 0;
  Tap3D got{};
  hole.plot(math::Vector(0, -1, 0), Pixel(10000, 20000, 30000), 4.0f, 0.8f,
            [&](const math::Vector &v, const Pixel &c, float age, float a) {
              got = {v, c, age, a};
              ++n;
            });
  HS_EXPECT_EQ(n, 1);
  HS_EXPECT_EQ((int)got.c.r, 10000);
  HS_EXPECT_EQ((int)got.c.g, 20000);
  HS_EXPECT_NEAR(got.age, 4.0f, 1e-6f);
  HS_EXPECT_NEAR(got.alpha, 0.8f, 1e-6f);
  HS_EXPECT_NEAR(got.v.y, -1.0f, 1e-6f);

  // Exact center: d=0 -> quintic_kernel(0)=0 -> the tap is dropped.
  n = 0;
  hole.plot(math::Vector(0, 1, 0), Pixel(10000, 20000, 30000), 0.0f, 1.0f,
            [&](const math::Vector &, const Pixel &, float, float) { ++n; });
  HS_EXPECT_EQ(n, 0);

  // Half-radius (d = 0.25 rad): alpha scaled by quintic_kernel(0.5) = 0.5,
  // colour untouched.
  math::Vector half(sinf(0.25f), cosf(0.25f), 0.0f); // 0.25 rad from +Y
  n = 0;
  hole.plot(half, Pixel(10000, 20000, 30000), 0.0f, 1.0f,
            [&](const math::Vector &, const Pixel &c, float, float a) {
              got.c = c;
              got.alpha = a;
              ++n;
            });
  HS_EXPECT_EQ(n, 1);
  HS_EXPECT_EQ((int)got.c.r, 10000);
  HS_EXPECT_EQ((int)got.c.g, 20000);
  HS_EXPECT_NEAR_REL(got.alpha, 0.5f, 0.01f);
}

/**
 * @brief Verifies Hole's origin and radius can be retuned after construction.
 */
inline void test_world_hole_setters() {
  math::Vector center(0, 1, 0); // start at +Y
  Filter::World::Hole hole(center, 0.5f);

  // At the initial center the point is fully masked (quintic_kernel(0) = 0).
  Tap3D got{};
  int n = 0;
  auto capture = [&](const math::Vector &, const Pixel &c, float, float a) {
    got.c = c;
    got.alpha = a;
    ++n;
  };
  hole.plot(center, Pixel(10000, 20000, 30000), 0.0f, 1.0f, capture);
  HS_EXPECT_EQ(n, 0);

  // The old center now lies well outside -> verbatim passthrough.
  center = math::Vector(0, -1, 0);
  hole.set_origin(center);
  hole.plot(math::Vector(0, 1, 0), Pixel(10000, 20000, 30000), 0.0f, 1.0f,
            capture);
  HS_EXPECT_EQ(n, 1);
  HS_EXPECT_EQ((int)got.c.r, 10000);
  HS_EXPECT_EQ((int)got.c.g, 20000);
  HS_EXPECT_NEAR(got.alpha, 1.0f, 1e-6f);

  // The new center emits nothing, confirming the mask followed the origin.
  hole.plot(center, Pixel(10000, 20000, 30000), 0.0f, 1.0f, capture);
  HS_EXPECT_EQ(n, 1);

  math::Vector quarter(sinf(0.25f), -cosf(0.25f), 0.0f);
  hole.set_radius(0.1f);
  hole.plot(quarter, Pixel(10000, 20000, 30000), 0.0f, 1.0f, capture);
  HS_EXPECT_EQ(n, 2);
  HS_EXPECT_NEAR(got.alpha, 1.0f, 1e-6f);

  hole.set_radius(0.5f);
  hole.plot(quarter, Pixel(10000, 20000, 30000), 0.0f, 1.0f, capture);
  HS_EXPECT_EQ(n, 3);
  HS_EXPECT_EQ((int)got.c.r, 10000);
  HS_EXPECT_NEAR(got.alpha, 0.5f, 0.005f);
}

/** @brief Verifies disabled radii pass every point and setters refresh the cap. */
inline void test_world_hole_radius_limits() {
  Filter::World::Hole hole(math::Y_AXIS, 0.1f);
  const math::Vector probe(sinf(0.25f), cosf(0.25f), 0.0f);
  for (float radius : {0.0f, -0.5f, 0.1f, 0.5f, 0.0f, 0.5f}) {
    hole.set_radius(radius);
    int count = 0;
    float alpha = -1.0f;
    hole.plot(probe, Pixel(1, 2, 3), 2.0f, 0.8f,
              [&](const math::Vector &v, const Pixel &c, float age, float a) {
                ++count;
                alpha = a;
                HS_EXPECT_EQ(v.x, probe.x);
                HS_EXPECT_EQ(v.y, probe.y);
                HS_EXPECT_EQ(c.r, 1);
                HS_EXPECT_EQ(age, 2.0f);
              });
    HS_EXPECT_EQ(count, 1);
    HS_EXPECT_NEAR(alpha, radius == 0.5f ? 0.4f : 0.8f, 0.004f);
  }
  for (float radius : {0.0f, -0.5f}) {
    Filter::World::Hole disabled(math::Y_AXIS, radius);
    int count = 0;
    disabled.plot(math::Y_AXIS, Pixel(1, 2, 3), 0.0f, 0.7f,
                  [&](const math::Vector &, const Pixel &, float, float a) {
                    ++count;
                    HS_EXPECT_EQ(a, 0.7f);
                  });
    HS_EXPECT_EQ(count, 1);
  }
}

/**
 * @brief Compares Hole alpha with an independent angular quintic oracle and
 * the float angle_between + quintic_kernel mask within PARITY_TOLERANCE.
 */
inline void test_world_hole_angular_reference() {
#ifdef HS_TEST_FAST_MATH
  constexpr float PARITY_TOLERANCE = 2e-4f;
#else
  constexpr float PARITY_TOLERANCE = 1e-5f;
#endif
  for (const math::Vector &center :
       {math::Y_AXIS, math::Vector(1.0f, 2.0f, -3.0f).normalized()}) {
    const math::Vector tangent = math::cross(center, math::X_AXIS).normalized();
    const math::Vector normalized_origin = (center * 3.0f).normalized();
    for (float radius : {0.05f, 0.5f, 1.2f, math::PI_F, 1.5f * math::PI_F,
                         2.0f * math::PI_F}) {
      Filter::World::Hole hole(center * 3.0f, radius);
      for (int i = 0; i <= 360; ++i) {
        const double angle = std::numbers::pi * i / 360.0;
        for (float scale : {0.998f, 1.0f - 2e-7f, 1.0f, 1.0f + 2e-7f, 1.002f}) {
          const math::Vector point =
              (center * math::fast_cosf(static_cast<float>(angle)) +
               tangent * math::fast_sinf(static_cast<float>(angle))) *
              scale;
          const double dot = static_cast<double>(point.x) * center.x +
                             static_cast<double>(point.y) * center.y +
                             static_cast<double>(point.z) * center.z;
          const double norm =
              std::sqrt((static_cast<double>(point.x) * point.x +
                         static_cast<double>(point.y) * point.y +
                         static_cast<double>(point.z) * point.z) *
                        (static_cast<double>(center.x) * center.x +
                         static_cast<double>(center.y) * center.y +
                         static_cast<double>(center.z) * center.z));
          const double t = std::min(
              std::acos(std::clamp(dot / norm, -1.0, 1.0)) / radius, 1.0);
          const double mask = t * t * t * (10.0 + t * (-15.0 + 6.0 * t));
          int count = 0;
          float alpha = 0.0f;
          hole.plot(point, Pixel(1, 2, 3), 0.0f, 0.8f,
                    [&](const math::Vector &, const Pixel &, float, float a) {
                      ++count;
                      alpha = a;
                    });
          HS_EXPECT_LE(count, 1);
          HS_EXPECT_NEAR(alpha, 0.8 * mask, 0.003f);
          const float distance = math::angle_between(point, normalized_origin);
          const float angle_between_mask =
              distance >= radius ? 1.0f
                                 : math::quintic_kernel(distance / radius);
          HS_EXPECT_NEAR(alpha,
                         angle_between_mask > 1e-8f ? 0.8f * angle_between_mask
                                                    : 0.0f,
                         PARITY_TOLERANCE);
          if (mask > 0.01)
            HS_EXPECT_EQ(count, 1);
          if (i == 360 && radius == math::PI_F)
            HS_EXPECT_NEAR(alpha, 0.8f, 1e-6f);
          if (i == 360 && radius > math::PI_F)
            HS_EXPECT_LT(alpha, 0.79f);
        }
      }
    }
  }
}

/**
 * @brief Verifies Orient rotates by the bound Orientation, and a single-frame
 *        (stationary) orientation emits one tap with age left untouched.
 */
inline void test_world_orient_rotates_and_keeps_static_age() {
  math::Quaternion q =
      math::make_rotation(math::Y_AXIS, math::PI_F / 2); // 90 deg about +Y
  const math::Orientation<> ori(q);
  Filter::World::Orient orient(ori);

  int n = 0;
  Tap3D got{};
  orient.plot(math::X_AXIS, Pixel(1000, 2000, 3000), 5.0f, 0.6f,
              [&](const math::Vector &v, const Pixel &c, float age, float a) {
                got = {v, c, age, a};
                ++n;
              });
  HS_EXPECT_EQ(n, 1);
  math::Vector expected = math::rotate(math::X_AXIS, q);
  HS_EXPECT_VEC(got.v, expected, 1e-4f);
  HS_EXPECT_PIXEL(got.c, 1000, 2000, 3000);
  HS_EXPECT_NEAR(got.age, 5.0f, 1e-4f);
  HS_EXPECT_NEAR(got.alpha, 0.6f, 1e-6f);
}

/**
 * @brief Orient forwards one endpoint pose and its planar basis.
 */
inline void test_world_orient_cull_edge_mirrors_plot() {
  static_assert(Filter::has_cull_edge<Filter::World::Orient>);
  math::Orientation<> ori;
  ori.push(math::make_rotation(math::Y_AXIS, math::PI_F / 4));
  // The newest pose differs from the oldest retained pose.
  ori.push(math::make_rotation(math::Y_AXIS, math::PI_F / 2));
  const Filter::World::Orient orient(ori);

  math::Vector seen;
  int n = 0;
  bool hit = orient.cull_edge(
      math::X_AXIS, math::X_AXIS, nullptr,
      [&](const math::Vector &a, const math::Vector &, const math::Basis *) {
        if (n == 0)
          seen = a;
        ++n;
        return false;
      });
  HS_EXPECT_FALSE(hit);
  HS_EXPECT_EQ(n, 1);
  const math::Vector expected = math::rotate(math::X_AXIS, ori.get());
  HS_EXPECT_VEC(seen, expected, 1e-4f);

  n = 0;
  hit = orient.cull_edge(
      math::X_AXIS, math::X_AXIS, nullptr,
      [&](const math::Vector &, const math::Vector &, const math::Basis *) {
        ++n;
        return true;
      });
  HS_EXPECT_TRUE(hit);
  HS_EXPECT_EQ(n, 1);

  // A planar edge rotates its basis alongside the endpoints.
  const math::Basis PB{math::X_AXIS, math::Y_AXIS, math::Z_AXIS};
  math::Vector normal;
  n = 0;
  orient.cull_edge(
      math::X_AXIS, math::X_AXIS, &PB,
      [&](const math::Vector &, const math::Vector &, const math::Basis *bp) {
        HS_EXPECT_TRUE(bp != nullptr);
        if (bp && n == 0)
          normal = bp->v;
        ++n;
        return false;
      });
  HS_EXPECT_EQ(n, 1);
  const math::Vector expected_normal = math::rotate(math::Y_AXIS, ori.get());
  HS_EXPECT_VEC(normal, expected_normal, 1e-4f);

  // An edge that sits outside a polar band until the orientation rotates it in:
  // the band predicate rejects the source endpoints, plot() lands the point
  // inside, and the cull must therefore keep the edge.
  math::Orientation<> tilt(math::make_rotation(math::Z_AXIS, math::PI_F / 2));
  Filter::World::Orient tilted(tilt);
  auto in_polar_band = [](const math::Vector &a, const math::Vector &b,
                          const math::Basis *) {
    return std::fabs(a.y) > 0.9f && std::fabs(b.y) > 0.9f;
  };
  HS_EXPECT_FALSE(in_polar_band(math::X_AXIS, math::X_AXIS, nullptr));
  math::Vector plotted{};
  tilted.plot(
      math::X_AXIS, Pixel(1, 1, 1), 0.0f, 1.0f,
      [&](const math::Vector &v, const Pixel &, float, float) { plotted = v; });
  HS_EXPECT_GT(std::fabs(plotted.y), 0.9f);
  HS_EXPECT_TRUE(
      tilted.cull_edge(math::X_AXIS, math::X_AXIS, nullptr, in_polar_band));
}

/**
 * @brief Verifies OrientSlice picks an orientation from a list by the point's
 *        projection onto an axis, then rotates by it.
 * @details Three orientations distinguish angular from linear selection.
 * Disabled and empty stages pass through their input.
 */
inline void test_world_orient_slice_selects_by_projection() {
  math::Orientation<> oris[3];
  oris[0].set(math::make_rotation(math::X_AXIS, math::PI_F / 2)); // index 0
  oris[1].set(math::make_rotation(math::Z_AXIS, math::PI_F / 2)); // index 1
  oris[2].set(math::make_rotation(math::Y_AXIS, math::PI_F / 3));
  std::span<const math::Orientation<>> span(oris, 3);
  Filter::World::OrientSlice slice(span, math::Y_AXIS);

  auto only_tap = [&](Filter::World::OrientSlice &stage,
                      const math::Vector &probe) {
    Tap3D out{};
    int count = 0;
    stage.plot(probe, Pixel(1000, 2000, 3000), 5.0f, 0.6f,
               [&](const math::Vector &v, const Pixel &c, float age, float a) {
                 out = {v, c, age, a};
                 ++count;
               });
    HS_EXPECT_EQ(count, 1);
    HS_EXPECT_PIXEL(out.c, 1000, 2000, 3000);
    HS_EXPECT_NEAR(out.age, 5.0f, 1e-6f);
    HS_EXPECT_NEAR(out.alpha, 0.6f, 1e-6f);
    return out.v;
  };

  math::Vector near_pos = math::Vector(0.15f, 0.98f, 0.0f).normalized();
  math::Vector exp_pos = math::rotate(near_pos, oris[2].get());
  math::Vector got_pos = only_tap(slice, near_pos);
  HS_EXPECT_VEC(got_pos, exp_pos, 1e-3f);

  math::Vector near_neg = math::Vector(0.15f, -0.98f, 0.0f).normalized();
  math::Vector exp_neg = math::rotate(near_neg, oris[0].get());
  math::Vector got_neg = only_tap(slice, near_neg);
  HS_EXPECT_VEC(got_neg, exp_neg, 1e-3f);

  const math::Vector mid = math::Vector(std::sqrt(0.84f), 0.4f, 0.0f);
  HS_EXPECT_VEC(only_tap(slice, mid), math::rotate(mid, oris[1].get()), 1e-3f);
  HS_EXPECT_VEC(only_tap(slice, math::Y_AXIS),
                math::rotate(math::Y_AXIS, oris[2].get()), 1e-3f);

  slice.set_axis(math::X_AXIS * 4.0f);
  HS_EXPECT_VEC(slice.get_axis(), math::X_AXIS, 1e-6f);
  HS_EXPECT_VEC(only_tap(slice, math::Y_AXIS),
                math::rotate(math::Y_AXIS, oris[1].get()), 1e-3f);
  const math::Vector probe(0.3f, std::sqrt(0.91f), 0.0f);
  HS_EXPECT_VEC(only_tap(slice, probe), math::rotate(probe, oris[1].get()),
                1e-3f);

  slice.set_enabled(false);
  math::Vector pass = only_tap(slice, near_pos);
  HS_EXPECT_VEC(pass, near_pos, 1e-6f);
  Filter::World::OrientSlice empty(std::span<const math::Orientation<>>{},
                                   math::Y_AXIS);
  HS_EXPECT_VEC(only_tap(empty, near_pos), near_pos, 1e-6f);
}

/**
 * @brief Verifies OrientSlice's clip-cull bounds the edge over every candidate
 *        slice, short-circuits on the first hit, rotates a planar basis, passes
 *        through when disabled or empty, and keeps an edge the selected slice
 *        carries into the band.
 * @details The endpoints can fall in different slices, so the cull spans all
 *          candidates.
 */
inline void test_world_orient_slice_cull_edge_bounds_all_slices() {
  static_assert(Filter::has_cull_edge<Filter::World::OrientSlice>);
  math::Orientation<> oris[2];
  oris[0].set(math::make_rotation(math::X_AXIS,
                                  math::PI_F / 2)); // leaves +X where it is
  oris[1].set(math::make_rotation(math::Z_AXIS, math::PI_F / 2));
  std::span<const math::Orientation<>> span(oris, 2);
  Filter::World::OrientSlice slice(span, math::Y_AXIS);

  math::Vector seen[2];
  int n = 0;
  bool hit = slice.cull_edge(
      math::X_AXIS, math::X_AXIS, nullptr,
      [&](const math::Vector &a, const math::Vector &, const math::Basis *) {
        if (n < 2)
          seen[n] = a;
        ++n;
        return false;
      });
  HS_EXPECT_FALSE(hit);
  // One end pose per candidate slice, in any order.
  const auto same_pair = [&](const math::Vector(&got)[2],
                             const math::Vector &axis) {
    const math::Vector e0 = math::rotate(axis, oris[0].get());
    const math::Vector e1 = math::rotate(axis, oris[1].get());
    return (approx_vec(got[0], e0, 1e-4f) && approx_vec(got[1], e1, 1e-4f)) ||
           (approx_vec(got[0], e1, 1e-4f) && approx_vec(got[1], e0, 1e-4f));
  };
  HS_EXPECT_EQ(n, 2);
  HS_EXPECT_TRUE(same_pair(seen, math::X_AXIS));

  n = 0;
  hit = slice.cull_edge(
      math::X_AXIS, math::X_AXIS, nullptr,
      [&](const math::Vector &, const math::Vector &, const math::Basis *) {
        ++n;
        return true;
      });
  HS_EXPECT_TRUE(hit);
  HS_EXPECT_EQ(n, 1);

  // A planar edge rotates its basis alongside the endpoints, per candidate.
  const math::Basis PB{math::X_AXIS, math::Y_AXIS, math::Z_AXIS};
  math::Vector normals[2];
  n = 0;
  slice.cull_edge(
      math::X_AXIS, math::X_AXIS, &PB,
      [&](const math::Vector &, const math::Vector &, const math::Basis *bp) {
        if (bp && n < 2)
          normals[n] = bp->v;
        ++n;
        return false;
      });
  HS_EXPECT_EQ(n, 2);
  HS_EXPECT_TRUE(same_pair(normals, math::Y_AXIS));

  // A probe near +Y selects the Z rotation, which swings it onto the |x| band:
  // the band predicate rejects the source endpoints, plot() lands the point
  // inside, and the cull must therefore keep the edge.
  const math::Vector probe = math::Vector(0.15f, 0.98f, 0.0f).normalized();
  auto in_x_band = [](const math::Vector &a, const math::Vector &b,
                      const math::Basis *) {
    return std::fabs(a.x) > 0.9f && std::fabs(b.x) > 0.9f;
  };
  HS_EXPECT_FALSE(in_x_band(probe, probe, nullptr));
  math::Vector plotted{};
  slice.plot(
      probe, Pixel(1, 1, 1), 0.0f, 1.0f,
      [&](const math::Vector &v, const Pixel &, float, float) { plotted = v; });
  HS_EXPECT_GT(std::fabs(plotted.x), 0.9f);
  HS_EXPECT_TRUE(slice.cull_edge(probe, probe, nullptr, in_x_band));

  // Disabled -> the edge reaches the tail once, unrotated.
  math::Vector passed{};
  auto record_once = [&](const math::Vector &a, const math::Vector &,
                         const math::Basis *) {
    passed = a;
    ++n;
    return false;
  };
  slice.set_enabled(false);
  n = 0;
  slice.cull_edge(math::X_AXIS, math::X_AXIS, nullptr, record_once);
  HS_EXPECT_EQ(n, 1);
  HS_EXPECT_VEC(passed, math::X_AXIS, 1e-6f);

  // An empty candidate list is the same passthrough.
  Filter::World::OrientSlice empty(std::span<const math::Orientation<>>{},
                                   math::Y_AXIS);
  n = 0;
  passed = math::Vector();
  empty.cull_edge(math::X_AXIS, math::X_AXIS, nullptr, record_once);
  HS_EXPECT_EQ(n, 1);
  HS_EXPECT_VEC(passed, math::X_AXIS, 1e-6f);
}

/**
 * @brief Verifies VertexReplicate fans a point onto N copies via rotations from
 *        vertices[0] to each vertex, every copy carrying the same source age.
 * @details Replication is spatial, not temporal. Probing with vertices[0] maps
 *          copy i back to vertices[i] exactly.
 */
inline void test_world_vertex_replicate_fanout_and_age() {
  constexpr int N = 3;
  std::array<math::Vector, N> verts = {math::X_AXIS, math::Y_AXIS,
                                       math::Z_AXIS};
  Filter::World::VertexReplicate<N> vr(verts);

  Tap3D taps[N]{};
  int n = 0;
  vr.plot(math::X_AXIS, Pixel(1000, 2000, 3000), 5.0f, 0.6f,
          [&](const math::Vector &v, const Pixel &c, float age, float a) {
            if (n < N)
              taps[n] = {v, c, age, a};
            ++n;
          });
  HS_EXPECT_EQ(n, N);
  // rotate(vertices[0], make_rotation(v0, v_i)) == v_i.
  for (int i = 0; i < N; ++i) {
    HS_EXPECT_VEC(taps[i].v, verts[i], 1e-4f);
    // Age is unchanged for every copy (no per-copy +i offset).
    HS_EXPECT_PIXEL(taps[i].c, 1000, 2000, 3000);
    HS_EXPECT_NEAR(taps[i].age, 5.0f, 1e-6f);
    HS_EXPECT_NEAR(taps[i].alpha, 0.6f, 1e-6f);
  }

  std::array<math::Vector, N> updated = {math::X_AXIS, -math::Y_AXIS,
                                         -math::Z_AXIS};
  vr.set_vertices(updated);
  n = 0;
  vr.plot(math::X_AXIS, Pixel(1000, 2000, 3000), 5.0f, 0.6f,
          [&](const math::Vector &v, const Pixel &c, float age, float a) {
            if (n < N)
              taps[n] = {v, c, age, a};
            ++n;
          });
  HS_EXPECT_EQ(n, N);
  for (int i = 0; i < N; ++i) {
    HS_EXPECT_VEC(taps[i].v, updated[i], 1e-4f);
    HS_EXPECT_PIXEL(taps[i].c, 1000, 2000, 3000);
    HS_EXPECT_NEAR(taps[i].age, 5.0f, 1e-6f);
    HS_EXPECT_NEAR(taps[i].alpha, 0.6f, 1e-6f);
  }
}

/**
 * @brief Verifies VertexReplicate's clip-cull re-emits the edge under the same
 *        rotations plot() applies, and short-circuits on the first hit.
 */
inline void test_world_vertex_replicate_cull_edge_mirrors_plot() {
  constexpr int N = 3;
  static_assert(Filter::has_cull_edge<Filter::World::VertexReplicate<N>>);
  std::array<math::Vector, N> verts = {math::X_AXIS, math::Y_AXIS,
                                       math::Z_AXIS};
  const Filter::World::VertexReplicate<N> vr(verts);

  math::Vector seen[N];
  int n = 0;
  bool hit = vr.cull_edge(
      math::X_AXIS, math::X_AXIS, nullptr,
      [&](const math::Vector &a, const math::Vector &, const math::Basis *) {
        if (n < N)
          seen[n] = a;
        ++n;
        return false;
      });
  HS_EXPECT_FALSE(hit);
  HS_EXPECT_EQ(n, N);
  for (int i = 0; i < N; ++i) {
    HS_EXPECT_VEC(seen[i], verts[i], 1e-4f);
  }

  n = 0;
  hit = vr.cull_edge(
      math::X_AXIS, math::X_AXIS, nullptr,
      [&](const math::Vector &, const math::Vector &, const math::Basis *) {
        ++n;
        return true;
      });
  HS_EXPECT_TRUE(hit);
  HS_EXPECT_EQ(n, 1);

  // A planar edge rotates its basis alongside the endpoints.
  const math::Basis PB{math::X_AXIS, math::Y_AXIS, math::Z_AXIS};
  math::Vector rotated_u[N];
  n = 0;
  vr.cull_edge(
      math::X_AXIS, math::X_AXIS, &PB,
      [&](const math::Vector &, const math::Vector &, const math::Basis *bp) {
        if (bp && n < N)
          rotated_u[n] = bp->u;
        ++n;
        return false;
      });
  HS_EXPECT_EQ(n, N);
  for (int i = 0; i < N; ++i) {
    HS_EXPECT_VEC(rotated_u[i], verts[i], 1e-4f);
  }
}

/** @brief Three replicated copies rotate every planar basis axis and reach copy two. */
inline void test_replicate_three_planar_basis_copies() {
  constexpr int W = 32;
  Filter::World::Replicate<W> replicate(3);
  const math::Basis BASIS{math::X_AXIS, math::Y_AXIS, math::Z_AXIS};
  int copies = 0;
  const bool hit = replicate.cull_edge(
      math::X_AXIS, math::Z_AXIS, &BASIS,
      [&](const math::Vector &a, const math::Vector &b,
          const math::Basis *forwarded) {
        HS_EXPECT_LT(copies, 3);
        HS_EXPECT_TRUE(forwarded != nullptr);
        if (!forwarded || copies >= 3)
          return false;
        const auto rotation =
            math::make_rotation(math::Y_AXIS, math::TWO_PI_F * copies / 3.0f);
        const auto expected = math::rotate(BASIS, rotation);
        HS_EXPECT_VEC(forwarded->u, expected.u, 1e-5f);
        HS_EXPECT_VEC(forwarded->v, expected.v, 1e-5f);
        HS_EXPECT_VEC(forwarded->w, expected.w, 1e-5f);
        HS_EXPECT_VEC(a, expected.u, 1e-5f);
        HS_EXPECT_VEC(b, expected.w, 1e-5f);
        ++copies;
        return math::distance_between(
                   a, math::rotate(math::X_AXIS,
                                   math::make_rotation(math::Y_AXIS,
                                                       2.0f * math::TWO_PI_F /
                                                           3.0f))) < 1e-5f;
      });
  HS_EXPECT_TRUE(hit);
  HS_EXPECT_EQ(copies, 3);
}

/** @brief Replicate's cull sees exactly the copies plot emits, for endpoints
 * and every planar basis axis. */
inline void test_replicate_cull_matches_plot_copies() {
  constexpr int W = 288;
  Filter::World::Replicate<W> replicate(W);
  const math::Vector a = math::Vector(0.3f, 0.8f, -0.5f).normalized();
  const math::Vector b = math::Vector(-0.6f, 0.1f, 0.7f).normalized();
  const math::Basis BASIS{math::X_AXIS, math::Y_AXIS, math::Z_AXIS};
#if defined(HS_TEST_FAST_MATH)
  // fast-math may contract plot's and cull_edge's loops differently.
  constexpr float TOLERANCE = 1e-3f;
#else
  constexpr float TOLERANCE = 0.0f;
#endif
  auto agrees = [](const math::Vector &p, const math::Vector &q) {
    return fabsf(p.x - q.x) <= TOLERANCE && fabsf(p.y - q.y) <= TOLERANCE &&
           fabsf(p.z - q.z) <= TOLERANCE;
  };
  auto plotted = [&](const math::Vector &v, int copy) {
    math::Vector out;
    int index = 0;
    replicate.plot(v, ::Pixel(), 0.0f, 1.0f,
                   [&](const math::Vector &r, const ::Pixel &, float, float) {
                     if (index++ == copy)
                       out = r;
                   });
    return out;
  };
  int copies = 0;
  int mismatches = 0;
  replicate.cull_edge(a, b, &BASIS,
                      [&](const math::Vector &ra, const math::Vector &rb,
                          const math::Basis *rp) {
                        const bool same =
                            agrees(ra, plotted(a, copies)) &&
                            agrees(rb, plotted(b, copies)) && rp &&
                            agrees(rp->u, plotted(BASIS.u, copies)) &&
                            agrees(rp->v, plotted(BASIS.v, copies)) &&
                            agrees(rp->w, plotted(BASIS.w, copies));
                        mismatches += same ? 0 : 1;
                        ++copies;
                        return false;
                      });
  HS_EXPECT_EQ(copies, W);
  HS_EXPECT_EQ(mismatches, 0);
}

/**
 * @brief Verifies Pipeline::could_intersect_clip walks the whole stage chain:
 *        each world stage's cull_edge feeds the next, an identity stage without
 *        one forwards the edge unchanged, and the sink runs the predicate.
 * @details The tail stage sees the head's rotated copies.
 */
inline void test_pipeline_could_intersect_clip_forwards_through_stages() {
  constexpr int W = 32, H = 16;
  const math::Quaternion q = math::make_rotation(math::X_AXIS, math::PI_F / 2);
  math::Orientation<> ori(q);
  Pipeline<W, H, Filter::World::Orient, Filter::World::Replicate<W>> pipe(ori,
                                                                          2);

  // Head image, then the tail's second Y-axis copy of that image.
  const math::Vector head_a = math::rotate(math::Y_AXIS, q);
  const math::Vector head_b = math::rotate(math::Z_AXIS, q);
  const math::Quaternion step = math::make_rotation(math::Y_AXIS, math::PI_F);
  const math::Vector tail_a = math::rotate(head_a, step).normalized();
  const math::Vector tail_b = math::rotate(head_b, step).normalized();

  math::Vector seen_a[2], seen_b[2];
  int n = 0;
  bool hit = pipe.could_intersect_clip(
      math::Y_AXIS, math::Z_AXIS, nullptr,
      [&](const math::Vector &a, const math::Vector &b, const math::Basis *) {
        if (n < 2) {
          seen_a[n] = a;
          seen_b[n] = b;
        }
        ++n;
        return false;
      });
  HS_EXPECT_FALSE(hit);
  // Orient's one endpoint pose x Replicate's two copies.
  HS_EXPECT_EQ(n, 2);
  HS_EXPECT_VEC(seen_a[0], head_a, 1e-4f);
  HS_EXPECT_VEC(seen_b[0], head_b, 1e-4f);
  HS_EXPECT_VEC(seen_a[1], tail_a, 1e-4f);
  HS_EXPECT_VEC(seen_b[1], tail_b, 1e-4f);

  // Only the composed transform reaches this target: neither the source
  // geometry nor the head-only image does.
  auto near_target = [&](const math::Vector &a, const math::Vector &,
                         const math::Basis *) {
    return math::distance_between(a, tail_a) < 1e-3f;
  };
  HS_EXPECT_FALSE(near_target(math::Y_AXIS, math::Z_AXIS, nullptr));
  HS_EXPECT_FALSE(near_target(head_a, head_b, nullptr));
  HS_EXPECT_TRUE(pipe.could_intersect_clip(math::Y_AXIS, math::Z_AXIS, nullptr,
                                           near_target));

  // First hit short-circuits the whole chain.
  n = 0;
  hit = pipe.could_intersect_clip(
      math::Y_AXIS, math::Z_AXIS, nullptr,
      [&](const math::Vector &, const math::Vector &, const math::Basis *) {
        ++n;
        return true;
      });
  HS_EXPECT_TRUE(hit);
  HS_EXPECT_EQ(n, 1);

  // An identity stage without cull_edge forwards the edge unchanged, so the
  // head's rotated copy still reaches the sink.
  Pipeline<W, H, Filter::World::Orient, Filter::Screen::AntiAlias<W, H>> plain(
      ori);
  math::Vector plain_a{};
  n = 0;
  plain.could_intersect_clip(
      math::Y_AXIS, math::Z_AXIS, nullptr,
      [&](const math::Vector &a, const math::Vector &, const math::Basis *) {
        plain_a = a;
        ++n;
        return false;
      });
  HS_EXPECT_EQ(n, 1);
  HS_EXPECT_VEC(plain_a, head_a, 1e-4f);

  // The filter-free sink is the terminal: it runs the predicate on the edge it
  // was handed and answers with it.
  Pipeline<W, H> sink;
  math::Vector sink_a{};
  n = 0;
  hit = sink.could_intersect_clip(
      math::Y_AXIS, math::Z_AXIS, nullptr,
      [&](const math::Vector &a, const math::Vector &, const math::Basis *) {
        sink_a = a;
        ++n;
        return true;
      });
  HS_EXPECT_TRUE(hit);
  HS_EXPECT_EQ(n, 1);
  HS_EXPECT_NEAR(sink_a.y, 1.0f, 1e-6f);

  // The planar basis rides the same chain.
  const math::Basis PB{math::X_AXIS, math::Y_AXIS, math::Z_AXIS};
  math::Vector tail_normal{};
  n = 0;
  pipe.could_intersect_clip(
      math::Y_AXIS, math::Z_AXIS, &PB,
      [&](const math::Vector &, const math::Vector &, const math::Basis *bp) {
        if (bp)
          tail_normal = bp->v;
        ++n;
        return false;
      });
  HS_EXPECT_EQ(n, 2);
  const math::Vector expected_normal =
      math::rotate(math::rotate(math::Y_AXIS, q), step);
  HS_EXPECT_VEC(tail_normal, expected_normal, 1e-4f);
}

/** @brief Sampling dispatch keeps lvalue visitors and a lazy fallback. */
inline void test_pipeline_sampling_edge_preserves_fallback_and_visitor() {
  struct Visitor {
    int calls = 0;
    Visitor() = default;
    Visitor(const Visitor &) = delete;
    bool operator()(const math::Vector &, const math::Vector &,
                    const math::Basis *) & {
      ++calls;
      return true;
    }
  } visitor;
  struct Bare {
  } bare;
  struct Sampling {
    int calls = 0;
    bool
    sampling_edge(const math::Vector &a, const math::Vector &b,
                  const math::Basis *basis,
                  FunctionRef<bool(const math::Vector &, const math::Vector &,
                                   const math::Basis *)>
                      predicate) {
      ++calls;
      return predicate(a, b, basis);
    }
  } sampling;
  int fallbacks = 0;
  auto fallback = [&] {
    ++fallbacks;
    return false;
  };
  HS_EXPECT_FALSE(pipeline_sampling_edge(bare, math::X_AXIS, math::Y_AXIS,
                                         nullptr, visitor, fallback));
  HS_EXPECT_EQ(fallbacks, 1);
  HS_EXPECT_EQ(visitor.calls, 0);
  HS_EXPECT_TRUE(pipeline_sampling_edge(sampling, math::X_AXIS, math::Y_AXIS,
                                        nullptr, visitor, fallback));
  HS_EXPECT_EQ(sampling.calls, 1);
  HS_EXPECT_EQ(visitor.calls, 1);
  HS_EXPECT_EQ(fallbacks, 1);
  HS_EXPECT_TRUE(pipeline_sampling_edge(bare, math::X_AXIS, math::Y_AXIS,
                                        nullptr, visitor));
  HS_EXPECT_EQ(visitor.calls, 2);
}

/**
 * @brief Verifies Mobius warps via stereographic -> Mobius -> inverse
 *        stereographic, with the default identity map and a non-identity map.
 * @details The default MobiusParams is the identity (a=1,b=0,c=0,d=1), so an
 *          interior point round-trips back to itself; a non-identity map
 *          actually moves it.
 */
inline void test_world_mobius_identity_and_transform() {
  const math::MobiusParams identity; // a=1,b=0,c=0,d=1
  Render::MobiusPlacement identity_placement(identity);
  identity_placement.advance();
  Filter::World::Mobius mob(identity_placement);

  const math::Vector v = math::Vector(0.4f, 0.3f, 0.86f).normalized();
  math::Vector out{};
  int n = 0;
  mob.plot(v, Pixel(1, 2, 3), 2.0f, 0.5f,
           [&](const math::Vector &o, const Pixel &, float, float) {
             out = o;
             ++n;
           });
  HS_EXPECT_EQ(n, 1);
  HS_EXPECT_VEC(out, v, 1e-3f);

  // A translation map f(z) = z + 1 moves the point and keeps it on the sphere.
  math::MobiusParams shift(1, 0, 1, 0, 0, 0, 1, 0); // a=1, b=1, c=0, d=1
  Render::MobiusPlacement shift_placement(shift);
  shift_placement.advance();
  Filter::World::Mobius mob2(shift_placement);
  math::Vector out2{};
  mob2.plot(
      v, Pixel(1, 1, 1), 0.0f, 1.0f,
      [&](const math::Vector &o, const Pixel &, float, float) { out2 = o; });
  HS_EXPECT_NEAR(out2.length(), 1.0f, 1e-3f);
  HS_EXPECT_GT(math::distance_between(out2, v), 0.05f);
  const math::Vector want = math::mobius_transform(v, shift);
  HS_EXPECT_VEC(out2, want, 1e-6f);
}

/** @brief A control edit after advance() enters the next interval: plots
 *         keep the committed map until the placement advances again. */
inline void test_world_mobius_edit_enters_next_interval() {
  const math::Vector v = math::Vector(0.4f, 0.3f, 0.86f).normalized();
  math::MobiusParams shift(1, 0, 1, 0, 0, 0, 1, 0);
  Render::MobiusPlacement placement(shift);
  placement.advance();
  Filter::World::Mobius mobius(placement);
  const math::Vector committed = math::mobius_transform(v, shift);
  const auto plotted = [&] {
    math::Vector out{};
    mobius.plot(
        v, Pixel(1, 1, 1), 0.0f, 1.0f,
        [&](const math::Vector &o, const Pixel &, float, float) { out = o; });
    return out;
  };
  shift.b.re = 2.0f;
  HS_EXPECT_VEC(plotted(), committed, 1e-6f);
  placement.advance();
  const math::Vector edited = math::mobius_transform(v, shift);
  HS_EXPECT_GT(math::distance_between(edited, committed), 0.05f);
  HS_EXPECT_VEC(plotted(), edited, 1e-6f);
  hs_test::StubEffect fx(32, 16);
  Canvas canvas(fx);
  HS_EXPECT_VEC(mobius.at_time(canvas, v, 0.35f),
                placement.at(0.35f).to_display(v), 1e-6f);
  for (float scale : {0x1p40f, 0x1p-40f}) {
    shift = math::MobiusParams(scale, 0, 2 * scale, 0, 0, 0, scale, 0);
    placement.reset();
    HS_EXPECT_VEC(plotted(), edited, 1e-6f);
    HS_EXPECT_VEC(plotted(), placement.at(1.0f).to_display(v), 1e-6f);
    HS_EXPECT_VEC(mobius.at_time(canvas, v, 0.5f), edited, 1e-6f);
  }
}

/** @brief A Mobius pipeline matches plotting its transformed point. */
inline void test_world_mobius_pipeline_parity() {
  const math::Vector v = math::Vector(0.4f, 0.3f, 0.86f).normalized();
  math::MobiusParams shift(1, 0, 1, 0, 0, 0, 1, 0);
  Render::MobiusPlacement placement(shift);
  placement.advance();
  Filter::World::Mobius mobius(placement);
  math::Vector transformed{};
  mobius.plot(v, Pixel(1, 1, 1), 0.0f, 1.0f,
              [&](const math::Vector &o, const Pixel &, float, float) {
                transformed = o;
              });
  constexpr int W = 32, H = 16;
  std::vector<Pixel> expected, actual;
  {
    hs_test::StubEffect fx(W, H);
    Pipeline<W, H, Filter::Screen::AntiAlias<W, H>> pipe;
    {
      Canvas canvas(fx);
      pipe.plot(canvas, transformed, Pixel(40000, 20000, 10000), 0.0f, 0.7f);
    }
    fx.advance_display();
    HS_EXPECT_GT(count_lit_canvas(fx), size_t{0});
    capture_frame<W, H>(fx, expected);
  }
  {
    hs_test::StubEffect fx(W, H);
    Pipeline<W, H, Filter::World::Mobius, Filter::Screen::AntiAlias<W, H>> pipe(
        mobius);
    {
      Canvas canvas(fx);
      pipe.plot(canvas, v, Pixel(40000, 20000, 10000), 0.0f, 0.7f);
    }
    fx.advance_display();
    capture_frame<W, H>(fx, actual);
  }
  for (size_t i = 0; i < expected.size(); ++i)
    HS_EXPECT_EQ(actual[i], expected[i]);
}

/** @brief A Mobius stage forces full-frame segment rendering. */
inline void test_world_mobius_forces_full_frame() {
  // Mobius offers no cull_edge bound, so the pipeline fold forces a
  // full-canvas render.
  static_assert(!Filter::has_cull_edge<Filter::World::Mobius>);
  HS_EXPECT_TRUE(Filter::World::Mobius::crosses_segments);
  HS_EXPECT_TRUE(
      (Pipeline<17, 9, Filter::World::Mobius>::any_crosses_segments));
}

} // namespace hs_test::filter_tests
