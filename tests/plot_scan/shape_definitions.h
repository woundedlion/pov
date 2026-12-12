/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Polygon, star, flower and distorted-ring definitions against analytic
 *        corner, petal, modulation and progress references.
 */

#include "tests/plot_scan/fixture.h"
#include "tests/plot_scan/sampling_fixture.h"

namespace hs_test {
namespace plot_scan_tests {

/** @brief Oblique frame shared by the shape-definition tests.
 * @return A basis whose axes are all oblique to the canvas axes. */
inline math::Basis oblique_shape_basis() {
  return math::make_basis(
      math::make_rotation(math::Vector(-0.6f, 0.2f, 0.7f).normalized(), 1.3f),
      math::Vector(0.5f, -0.3f, 0.8f).normalized());
}

/** @brief Chart-plane SDF distance error at a corner from the fast acos and
 *         cosine approximations, radians. */
inline constexpr float CHART_DISTANCE_TOL = 1e-2f;

/** @brief Expected corner frame and radius of a regular shape.
 * @param b Supplied basis.
 * @param radius Shape radius in hemisphere units.
 * @param frame Receives b, or (−u, −v, w) past radius 1.
 * @return The radius about the frame's axis, in hemisphere units. */
inline float expected_corner_frame(const math::Basis &b, float radius,
                                   math::Basis &frame) {
  const bool far = radius > 1.0f;
  frame = far ? math::Basis{-b.u, -b.v, b.w} : b;
  return far ? 2.0f - radius : radius;
}

/** @brief The corner frame folds to the antipodal basis past radius 1 and
 *         keeps the supplied basis up to it. */
inline void test_regular_shape_corner_frame_folds_past_equator() {
  const math::Basis b = oblique_shape_basis();
  for (float radius : {0.0f, 0.4f, 1.0f, 1.0001f, 1.6f, 2.0f}) {
    HS_CONTEXT("radius (x10000)", int(radius * 10000));
    math::Basis frame;
    const float folded = expected_corner_frame(b, radius, frame);
    const Render::RegularShape shape(b, radius, 5, 0.3f);
    const math::Basis corner = shape.corner_basis();
    HS_EXPECT_EQ(shape.folded(), radius > 1.0f);
    HS_EXPECT_VEC(corner.u, frame.u, 0.0f);
    HS_EXPECT_VEC(corner.v, frame.v, 0.0f);
    HS_EXPECT_VEC(corner.w, frame.w, 0.0f);
    HS_EXPECT_NEAR(shape.corner_radius(), folded, 1e-7f);
    HS_EXPECT_NEAR(shape.corner_polar(), folded * (math::PI_F / 2.0f), 1e-6f);
  }
}

/** @brief Polygon samples, fills and the planar chart follow the folded frame. */
inline void test_polygon_corners_follow_definition() {
  const math::Basis b = oblique_shape_basis();
  for (int sides : {3, 5})
    for (float origin : {0.0f, 0.9f, -2.2f})
      for (float radius : {0.3f, 0.95f, 1.05f, 1.7f}) {
        HS_CONTEXT("sides x 1000 + origin (x10) / radius (x100)",
                   sides * 1000 + int(origin * 10), int(radius * 100));
        math::Basis frame;
        const float folded = expected_corner_frame(b, radius, frame);
        const Render::Polygon polygon(b, radius, sides, origin);
        math::Basis storage;
        const auto *chart =
            Plot::PlanarProjection::edge_basis(polygon, storage);
        HS_EXPECT_VEC(chart->v, frame.v, 1e-6f);
        ScratchScope scope(plot_arena());
        Fragments geodesic, planar;
        geodesic.bind(plot_arena(), sides + 2);
        planar.bind(plot_arena(), sides + 2);
        Plot::Polygon<Plot::GeodesicProjection>::sample(geodesic, polygon);
        Plot::Polygon<Plot::PlanarProjection>::sample(planar, polygon);
        HS_EXPECT_SIZE_OR_RETURN(geodesic, size_t(sides + 1));
        HS_EXPECT_SIZE_OR_RETURN(planar, size_t(sides + 1));
        const SDF::PlanarPolygon planar_fill(polygon);
        const SDF::SphericalPolygon spherical_fill(polygon);
        for (int k = 0; k <= sides; ++k) {
          const math::Vector corner = ring_reference_point(
              frame, folded, origin, (k % sides + 0.5) / sides);
          HS_EXPECT_VEC(geodesic[k].pos, corner, 2e-6f);
          HS_EXPECT_VEC(planar[k].pos, corner, 2e-6f);
          HS_EXPECT_NEAR(geodesic[k].v0, float(k) / sides, 1e-6f);
          HS_EXPECT_NEAR(planar[k].v0, float(k) / sides, 1e-6f);
          HS_EXPECT_NEAR(SDF::distance_of(planar_fill, corner).dist, 0.0f,
                         CHART_DISTANCE_TOL);
          HS_EXPECT_NEAR(SDF::distance_of(spherical_fill, corner).dist, 0.0f,
                         2e-3f);
        }
        // The closing edge's midpoint sits on the fill boundary at the origin.
        const math::Vector midpoint =
            (geodesic[0].pos + geodesic[sides - 1].pos).normalized();
        HS_EXPECT_NEAR(SDF::distance_of(spherical_fill, midpoint).dist, 0.0f,
                       2e-3f);
        HS_EXPECT_NEAR(
            progress_gap(ring_reference_progress(frame, origin, midpoint), 0.0),
            0.0, 1e-5);
      }
}

/**
 * @brief Checks Star corners against the definition: corner i at corner-frame
 *        azimuth origin + iπ/n, tips at corner_polar() and inner corners at
 *        corner_polar()·STAR_INNER_RATIO.
 * @param points Samples of one star; the last repeats the first.
 * @param star Star that was sampled.
 * @param tol Position tolerance.
 */
inline void expect_star_corners(const Fragments &points,
                                const Render::Star &star, float tol) {
  math::Basis frame;
  const float folded = expected_corner_frame(star.basis, star.radius, frame);
  const int corners = 2 * star.sides;
  HS_EXPECT_SIZE_OR_RETURN(points, size_t(corners + 1));
  for (int i = 0; i <= corners; ++i) {
    const float r = i % 2 ? folded * Render::STAR_INNER_RATIO : folded;
    HS_EXPECT_VEC(points[i].pos,
                  ring_reference_point(frame, r, star.phase_origin,
                                       double(i % corners) / corners),
                  tol);
  }
}

/** @brief Every Star sampler places corner i at the definition's position, the
 *         register sampler gives it progress i/(2n), and the filled SDF star
 *         passes through each tip with progress k/n there. */
inline void test_star_corners_follow_definition() {
  using Star = Plot::Star<Plot::PlanarProjection>;
  const math::Basis b = oblique_shape_basis();
  for (float origin : {0.0f, 0.7f, -1.9f})
    for (float radius : {0.4f, 0.98f, 1.3f, 1.8f}) {
      HS_CONTEXT("origin (x10) / radius (x100)", int(origin * 10),
                 int(radius * 100));
      constexpr int SIDES = 5;
      const Render::Star star(b, radius, SIDES, origin);
      ScratchScope scope(plot_arena());
      Fragments sampled, positions, cached, charted;
      for (Fragments *points : {&sampled, &positions, &cached, &charted})
        points->bind(plot_arena(), 2 * SIDES + 2);
      float chart_x[2 * SIDES], chart_y[2 * SIDES];
      math::Basis storage;
      const math::Basis &chart =
          *Plot::PlanarProjection::edge_basis(star, storage);
      Star::sample(sampled, star);
      Star::sample_positions(positions, star);
      Star::sample_positions(cached, star, Star::radius_trig(radius),
                             Star::step_trig(SIDES));
      Star::sample_chart_positions(charted, chart_x, chart_y, star,
                                   Star::radius_trig(radius),
                                   Star::step_trig(SIDES), chart);
      HS_EXPECT_SIZE_OR_RETURN(sampled, size_t(2 * SIDES + 1));
      expect_star_corners(sampled, star, 2e-6f);
      expect_star_corners(positions, star, 2e-5f);
      expect_star_corners(cached, star, 2e-5f);
      expect_star_corners(charted, star, 2e-5f);
      for (int i = 0; i <= 2 * SIDES; ++i)
        HS_EXPECT_NEAR(sampled[i].v0, float(i) / (2 * SIDES), 1e-6f);

      const SDF::Star fill(star);
      for (int k = 0; k < SIDES; ++k) {
        const SDF::DistanceResult tip =
            SDF::distance_of(fill, sampled[2 * k].pos);
        HS_EXPECT_NEAR(tip.dist, 0.0f, CHART_DISTANCE_TOL);
        HS_EXPECT_LE(std::fabs(progress_gap(tip.t, double(k) / SIDES)), 1e-3);
      }
    }
}

/** @brief Continuous Star levels keep the supplied basis past radius 1: tips at
 *         colatitude radius·π/2 and azimuth origin + 2πk/n about basis.v. */
inline void test_star_continuous_tips_follow_supplied_basis() {
  const math::Basis b = oblique_shape_basis();
  constexpr int SIDES = 6;
  for (float origin : {0.0f, 1.1f})
    for (float radius : {0.6f, 1.4f}) {
      HS_CONTEXT("origin (x10) / radius (x10)", int(origin * 10),
                 int(radius * 10));
      ScratchScope scope(plot_arena());
      Fragments points;
      points.bind(plot_arena(), 2 * SIDES + 2);
      Plot::Star<Plot::GeodesicProjection>::sample_continuous(
          points, Render::Star(b, radius, SIDES, origin));
      HS_EXPECT_SIZE_OR_RETURN(points, size_t(2 * SIDES + 1));
      for (int k = 0; k < SIDES; ++k) {
        HS_EXPECT_VEC(
            points[2 * k].pos,
            ring_reference_point(b, radius, origin, double(k) / SIDES), 2e-6f);
        HS_EXPECT_NEAR(points[2 * k].v0, float(k) / SIDES, 1e-6f);
      }
    }
}

/** @brief Flower vertex i sits at corner-frame azimuth origin + iπ/n,
 *         corner_polar() from the centre −corner_basis().v, with progress
 *         i/(2n); the filled flower's petal tips sit at origin + 2πk/n. */
inline void test_flower_vertices_and_petals_follow_definition() {
  const math::Basis b = oblique_shape_basis();
  constexpr int SIDES = 5;
  for (float origin : {0.0f, 0.8f})
    for (float radius : {0.5f, 1.4f}) {
      HS_CONTEXT("origin (x10) / radius (x10)", int(origin * 10),
                 int(radius * 10));
      math::Basis frame;
      const float folded = expected_corner_frame(b, radius, frame);
      const Render::Flower flower(b, radius, SIDES, origin);
      ScratchScope scope(plot_arena());
      Fragments points;
      points.bind(plot_arena(), 2 * SIDES + 2);
      Plot::Flower::sample(points, flower);
      HS_EXPECT_SIZE_OR_RETURN(points, size_t(2 * SIDES + 1));
      for (int i = 0; i <= 2 * SIDES; ++i) {
        HS_EXPECT_VEC(
            points[i].pos,
            ring_reference_point(frame, 2.0f - folded, origin,
                                 double(i % (2 * SIDES)) / (2 * SIDES)),
            2e-6f);
        HS_EXPECT_NEAR(points[i].v0, float(i) / (2 * SIDES), 1e-6f);
      }
      HS_EXPECT_VEC(Plot::Flower::chart_basis(flower).v, frame.v, 1e-6f);

      const SDF::Flower fill(flower);
      const float sign = radius > 1.0f ? -1.0f : 1.0f;
      for (int k = 0; k < SIDES; ++k) {
        const math::Vector tip = ring_reference_point(
            frame, 2.0f - folded, origin, double(k) / SIDES);
        const math::Vector gap = ring_reference_point(
            frame, 2.0f - folded, origin, (k + 0.5) / SIDES);
        HS_EXPECT_NEAR(SDF::distance_of(fill, tip).dist, 0.0f, 2e-3f);
        HS_EXPECT_GT(sign * SDF::distance_of(fill, gap).dist, 0.05f);
      }
    }
}

/** @brief Asymmetric colatitude shift used by the distorted-ring tests.
 * @param s Progress in turns.
 * @return Shift in radians; nonzero mean and no rotational symmetry. */
inline float asymmetric_shift(float s) {
  return 0.06f + 0.1f * sinf(2.0f * math::PI_F * s) +
         0.05f * cosf(6.0f * math::PI_F * s);
}

/** @brief Upper bound on |asymmetric_shift|. */
inline constexpr float ASYMMETRIC_SHIFT_BOUND = 0.21f;

/** @brief Point of a distorted ring in the supplied basis, in double
 *         precision: colatitude radius·π/2 + shift(s), azimuth origin + 2πs.
 * @param b Ring frame.
 * @param radius Ring radius in hemisphere units.
 * @param origin Phase origin, radians.
 * @param s Progress in turns.
 * @return Unit direction. */
inline math::Vector distorted_reference_point(const math::Basis &b,
                                              float radius, float origin,
                                              float s) {
  const double hemisphere = std::acos(-1.0) / 2.0;
  return ring_reference_point(
      b, radius + double(asymmetric_shift(s)) / hemisphere, origin, s);
}

/** @brief The distorted ring's shift lands at its progress in the supplied
 *         basis at every radius: Plot samples, point(), and both SDF modes
 *         agree with the analytic centreline and report its progress. */
inline void test_distorted_ring_shift_lands_at_progress() {
  constexpr int W = 96, H = 48, KNOTS = 48;
  const math::Basis b = oblique_shape_basis();
  for (float origin : {0.0f, 1.3f, -2.6f})
    for (float radius : {0.4f, 1.0f, 1.6f}) {
      HS_CONTEXT("origin (x10) / radius (x10)", int(origin * 10),
                 int(radius * 10));
      const Render::DistortedRing shape(Render::Ring(b, radius, origin),
                                        asymmetric_shift);
      ScratchScope scope(plot_arena());
      Fragments points;
      points.bind(plot_arena(), W + 2);
      Plot::DistortedRing::sample<W, H>(points, shape);
      HS_EXPECT_SIZE_OR_RETURN(points, size_t(W + 1));
      float knots[KNOTS];
      for (int k = 0; k < KNOTS; ++k)
        knots[k] = asymmetric_shift(float(k) / KNOTS);
      SDF::KnotPrefilter prefilter;
      const SDF::DistortedRing function_ring(shape, 0.02f,
                                             ASYMMETRIC_SHIFT_BOUND);
      const SDF::DistortedRing knot_ring(shape.centerline, 0.02f, knots, KNOTS,
                                         prefilter);
      for (int i = 0; i < W; ++i) {
        const float s = float(i) / W;
        const math::Vector expected =
            distorted_reference_point(b, radius, origin, s);
        HS_EXPECT_VEC(points[i].pos, expected, 2e-5f);
        HS_EXPECT_NEAR(points[i].v0, s, 1e-6f);
        HS_EXPECT_VEC(shape.point(s), expected, 2e-6f);
        const SDF::DistanceResult on =
            SDF::distance_of(function_ring, expected);
        HS_EXPECT_NEAR(on.raw_dist, 0.0f, 2e-3f);
        HS_EXPECT_LE(std::fabs(progress_gap(on.t, s)), 1e-3);
      }
      for (int k = 0; k < KNOTS; ++k) {
        const float s = float(k) / KNOTS;
        const SDF::DistanceResult on = SDF::distance_of(
            knot_ring, distorted_reference_point(b, radius, origin, s));
        HS_EXPECT_NEAR(on.raw_dist, 0.0f, 2e-3f);
        HS_EXPECT_LE(std::fabs(progress_gap(on.t, s)), 1e-3);
      }
    }
}

/** @brief A scanned star reports the corner-frame progress of every covered
 *         direction in v0, below and above radius 1. */
inline void test_scan_star_v0_is_corner_progress() {
  constexpr int W = 96, H = 48;
  const math::Basis b = oblique_shape_basis();
  for (float radius : {0.45f, 1.4f}) {
    HS_CONTEXT("radius (x100)", int(radius * 100));
    constexpr float ORIGIN = 0.9f;
    math::Basis frame;
    expected_corner_frame(b, radius, frame);
    int checked = 0;
    double worst = 0.0;
    hs_test::StubEffect fx(W, H);
    Pipeline<W, H> pipe;
    {
      Canvas canvas(fx);
      Scan::Star::draw<W, H>(
          pipe, canvas, Render::Star(b, radius, 5, ORIGIN),
          [&](const math::Vector &p, Fragment &f) {
            f.color = Color4(Pixel(60000, 60000, 60000), 1.0f);
            if (std::fabs(math::dot(p, frame.v)) > 0.995f)
              return;
            worst = fold_worst(
                worst, std::fabs(progress_gap(
                           f.v0, ring_reference_progress(frame, ORIGIN, p))));
            ++checked;
          });
    }
    HS_EXPECT_GT(checked, 50);
    HS_EXPECT_LE(worst, 1e-3);
  }
}

} // namespace plot_scan_tests
} // namespace hs_test
