/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Checks that SDF interval culling retains required pixels. */

#include "tests/sdf/common.h"
#include <numbers>

namespace hs_test::sdf_tests {

// ============================================================================
// Interval-cull conservativeness: the cull may over-visit but must never drop
// a pixel belonging to the shape.
// ============================================================================

/**
 * @brief Checks that a full-row request emits no explicit spans.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam Shape Shape exposing horizontal intervals.
 * @param shape Shape requesting the full row.
 * @param row Canvas row index.
 */
template <int W, int H, typename Shape>
inline void expect_full_row_request(const Shape &shape, int row) {
  int spans = 0;
  const bool handled = shape.template get_horizontal_intervals<W, H>(
      row, [&](float, float) { ++spans; });
  HS_EXPECT_FALSE(handled);
  HS_EXPECT_EQ(spans, 0);
}

/**
 * @brief Records pixels emitted by an interval scan.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam Intervals Horizontal interval provider.
 * @param bounds Vertical scan bounds.
 * @param intervals Horizontal interval provider.
 * @param visited Output flag grid (W*H), set to 1 for each visited pixel.
 * @details Drives the full canvas with no clip.
 */
template <int W, int H, typename Intervals>
inline void scan_visited(SDF::Bounds bounds, Intervals &&intervals,
                         std::vector<uint8_t> &visited) {
  visited.assign(static_cast<size_t>(W) * H, 0);
  int y_lo = std::max(0, bounds.y_min);
  int y_hi = std::min(H - 1, bounds.y_max);
  if (y_lo > y_hi)
    return;
  Scan::scan_region<W, H>(y_lo, y_hi, std::forward<Intervals>(intervals),
                          [&](int wx, int y, const math::Vector &, int run) {
                            HS_EXPECT_GE(wx, 0);
                            HS_EXPECT_LE(wx + run, W);
                            HS_EXPECT_GE(y, 0);
                            HS_EXPECT_LT(y, H);
                            for (int i = 0; i < run; ++i)
                              if (wx + i >= 0 && wx + i < W && y >= 0 && y < H)
                                visited[static_cast<size_t>(y) * W + wx + i] =
                                    1;
                            return run;
                          });
}

/**
 * @brief Records the pixels visited by a shape's cull walk.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam Shape Shape exposing vertical bounds and horizontal intervals.
 * @param shape Shape under test.
 * @param visited Output flags in row-major order.
 */
template <int W, int H, typename Shape>
inline void cull_visited(const Shape &shape, std::vector<uint8_t> &visited) {
  scan_visited<W, H>(
      shape.template get_vertical_bounds<H>(),
      [&](int y, auto &&out) {
        return shape.template get_horizontal_intervals<W, H>(y, out);
      },
      visited);
}

/** @brief Selected and visited pixel counts for a cull coverage check. */
struct CullCoverage {
  int selected; ///< Pixels selected by the coverage predicate.
  int visited;  ///< Pixels visited by the cull walk.
};

/**
 * @brief Checks that the cull visits every pixel selected by a distance predicate.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam Shape Shape exposing cull bounds and distance.
 * @tparam Predicate Callable selecting pixels by distance and pixel width.
 * @param shape Shape under test.
 * @param label Context shown for a failing case.
 * @param kind Context shown for a failing pixel.
 * @param predicate Selects the pixels that must be visited.
 * @param require_cull Require fewer visits than a full canvas.
 * @return Counts of pixels selected by the predicate and visited by the cull.
 */
template <int W, int H, typename Shape, typename Predicate>
inline CullCoverage expect_cull_covers(const Shape &shape, const char *label,
                                       const char *kind, Predicate predicate,
                                       bool require_cull) {
  HS_CONTEXT(label);
  if (!math::TrigLUT<W, H>::initialized)
    math::TrigLUT<W, H>::init();
  std::vector<uint8_t> visited;
  cull_visited<W, H>(shape, visited);
  constexpr float PIXEL_WIDTH = 2.0f * math::PI_F / W;
  int selected = 0;
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      const auto distance =
          SDF::distance_of(shape, math::pixel_to_vector<W, H>(x, y));
      if (predicate(distance, PIXEL_WIDTH)) {
        ++selected;
        HS_CONTEXT(kind, x, y);
        HS_EXPECT_TRUE(visited[static_cast<size_t>(y) * W + x]);
      }
    }
  HS_EXPECT_GT(selected, 0);
  const int count =
      static_cast<int>(std::count(visited.begin(), visited.end(), 1));
  if (require_cull)
    HS_EXPECT_LT(count, W * H);
  return {selected, count};
}

/**
 * @brief Asserts no pixel clearly inside the shape is dropped by the cull.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam Shape SDF shape type providing the cull and distance interface.
 * @param shape Shape under test.
 * @param label Caller-identifying label reported with each failing pixel.
 * @param require_cull Require fewer visits than a full canvas.
 * @return Count of visited pixels.
 * @details Asserts at least one interior pixel.
 */
template <int W, int H, typename Shape>
inline int expect_cull_covers_interior(const Shape &shape, const char *label,
                                       bool require_cull = true) {
  const int count =
      expect_cull_covers<W, H>(
          shape, label, "interior px",
          [](const auto &r, float width) { return r.dist < -width; },
          require_cull)
          .visited;
  HS_EXPECT_GT(count, 0);
  return count;
}

/** @brief Coverage above which expect_cull_covers_painted requires a visit. */
inline constexpr float PAINTED_ALPHA = Scan::MIN_ALPHA;

/**
 * @brief Asserts no pixel the rasterizer would paint is dropped by the cull.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam Shape SDF shape type providing the cull and distance interface.
 * @param shape Shape under test.
 * @param label Caller-identifying label reported with each failing pixel.
 * @param require_cull Require fewer visits than a full canvas.
 * @return Count of visited pixels.
 * @details A pixel counts as painted when its rasterizer coverage (solid or
 *   stroke ramp) exceeds `PAINTED_ALPHA`.
 */
template <int W, int H, typename Shape>
inline int expect_cull_covers_painted(const Shape &shape, const char *label,
                                      bool require_cull = true) {
  const int count = expect_cull_covers<W, H>(
                        shape, label, "painted px",
                        [](const auto &r, float) {
                          return Scan::SampleCoverage<W>{}(r, Shape::is_solid) >
                                 PAINTED_ALPHA;
                        },
                        require_cull)
                        .visited;
  HS_EXPECT_GT(count, 0);
  return count;
}

/**
 * @brief Asserts no pixel the AA band would shade is dropped by the cull.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @tparam Shape SDF shape type providing the cull and distance interface.
 * @param shape Shape under test.
 * @param label Caller-identifying label reported with each failing pixel.
 * @param require_cull Require fewer visits than a full canvas.
 * @return Count of visited pixels.
 * @details Every pixel under pixel_width carries non-zero coverage.
 */
template <int W, int H, typename Shape>
inline int expect_cull_covers_fringe(const Shape &shape, const char *label,
                                     bool require_cull = true) {
  const int count =
      expect_cull_covers<W, H>(
          shape, label, "paintable px",
          [](const auto &r, float width) { return r.dist < width; },
          require_cull)
          .visited;
  HS_EXPECT_GT(count, 0);
  return count;
}

/**
 * @brief Verifies the Star / PlanarPolygon / SphericalPolygon cull covers the
 *   whole AA fringe.
 * @details All three read a shallow radial gradient at the tips, which the
 *   circumscribed-disc clamp in distance() bounds.
 */
inline void test_star_polygon_cull_covers_aa_fringe() {
  constexpr int W = 96, H = 48;
  const math::Vector AXES[] = {math::Vector(0, 1, 0), math::Vector(1, 0, 0),
                               math::Vector(0.3f, -0.8f, 0.5f)};
  int total = 0;
  for (const math::Vector &axis : AXES) {
    math::Basis basis = math::make_basis(math::Quaternion(), axis);
    for (float radius : {0.03f, 0.3f, 0.9f}) {
      for (int sides : {5, 8}) {
        SDF::Star star(Render::Star(basis, radius, sides));
        total += expect_cull_covers_fringe<W, H>(star, "star");

        SDF::PlanarPolygon poly(Render::Polygon(basis, radius, sides));
        total += expect_cull_covers_fringe<W, H>(poly, "planar polygon");

        SDF::SphericalPolygon sphpoly(Render::Polygon(basis, radius, sides));
        total += expect_cull_covers_fringe<W, H>(sphpoly, "spherical polygon");
      }
    }
  }
  HS_EXPECT_GT(total, 1000);
}

/** @brief Annular angle bounds contain the reference angle before pixel rounding. */
inline void test_annular_angles_bound_reference() {
  static_assert(SDF::ANNULAR_ANGLE_PAD >= math::FAST_ACOS_PEAK_ERROR);
  for (int i = 0; i <= 1000; ++i) {
    const float cosine = 2.0f * i / 1000 - 1.0f;
    float angle_min, angle_max;
    HS_EXPECT_TRUE(SDF::annular_band_angles(cosine, cosine, 0, 0, 1, angle_min,
                                            angle_max));
    const float reference = std::acos(cosine);
    HS_EXPECT_LE(angle_min, reference);
    HS_EXPECT_GE(angle_max, reference);
  }
  float angle_min, angle_max;
  HS_EXPECT_FALSE(
      SDF::annular_band_angles(2, 3, 0, 0, 1, angle_min, angle_max));
}

/** @brief Verifies interval cull coverage over the sampled orientation/radius grid. */
template <int W, int H>
inline void test_cull_covers_interior_over_orientation_grid() {
  HS_CONTEXT("grid", W, H);

  const math::Vector AXES[] = {
      math::Vector(0, 1, 0),          math::Vector(0, -1, 0),
      math::Vector(1, 0, 0),          math::Vector(0, 0, 1),
      math::Vector(1, 1, 0.4f),       math::Vector(-0.5f, 0.7f, -0.6f),
      math::Vector(0.3f, -0.8f, 0.5f)};

  for (const math::Vector &axis : AXES) {
    math::Basis basis = math::make_basis(math::Quaternion(), axis);
    for (float radius : {0.3f, 0.6f, 0.9f}) {
      SDF::Ring ring(Render::Ring(basis, radius), /*thickness=*/0.25f);
      expect_cull_covers_interior<W, H>(ring, "ring");
      expect_cull_covers_painted<W, H>(ring, "ring");
      SDF::FlatDistortedRing flat_ring(Render::Ring(basis, radius), 0.25f);
      expect_cull_covers_interior<W, H>(flat_ring, "flat distorted ring");
      expect_cull_covers_fringe<W, H>(flat_ring, "flat distorted ring");

      SDF::SphericalPolygon spoly(Render::Polygon(basis, radius, /*sides=*/5));
      expect_cull_covers_interior<W, H>(spoly, "spherical polygon");

      SDF::Star star(Render::Star(basis, radius, /*sides=*/5));
      expect_cull_covers_interior<W, H>(star, "star");

      SDF::PlanarPolygon ppoly(Render::Polygon(
          basis, /*radius=*/radius / (math::PI_F / 2.0f), /*sides=*/6));
      expect_cull_covers_interior<W, H>(ppoly, "planar polygon");
      const SDF::Union combined(ppoly, star);
      expect_cull_covers_interior<W, H>(combined, "polygon-star union");
      expect_cull_covers_fringe<W, H>(combined, "polygon-star union");

      SDF::Flower flower(Render::Flower(basis, radius, /*sides=*/5));
      expect_cull_covers_interior<W, H>(flower, "flower");
      expect_cull_covers_painted<W, H>(flower, "flower");
    }
  }
}

/**
 * @brief Verifies a pole-axis ring's row band skips the pole rows its stroke
 *        never reaches, while still covering every interior pixel.
 * @details A ring about +Y is the worst case for a loose latitude band: its
 *   axis has no horizontal projection, so every row inside the band is
 *   full-width scanned.
 */
inline void test_pole_axis_ring_bounds_skip_pole_rows() {
  constexpr int W = 96, H = 48;
  math::Basis basis = equator_basis();
  SDF::Ring ring(Render::Ring(basis, /*radius=*/0.6f), /*thickness=*/0.25f);

  auto bounds = ring.get_vertical_bounds<H>();
  HS_EXPECT_GT(bounds.y_min, 0);
  HS_EXPECT_LT(bounds.y_max, H - 1);
  expect_cull_covers_interior<W, H>(ring, "pole-axis ring");
  expect_cull_covers_painted<W, H>(ring, "pole-axis ring");
}

/** @brief Linearized ring bounds retain every row with visible stroke alpha. */
inline void test_linearized_ring_bounds_cover_visible_rows() {
  constexpr int W = 288, H = 144;
  const math::Basis basis = equator_basis();
  int linearized = 0;
  for (int radius_index = 1; radius_index < 100; ++radius_index) {
    for (float thickness : {0.445f, 0.7f, 1.1f, 1.5f}) {
      const SDF::Ring ring(Render::Ring(basis, radius_index * 0.02f),
                           thickness);
      if (ring.inv_sin_target == 0.0f)
        continue;
      ++linearized;
      const auto bounds = ring.get_vertical_bounds<H>();
      for (int y = 0; y < H; ++y) {
        const auto point = math::pixel_to_vector<W, H>(0, y);
        if (ring.stroke_alpha(math::dot(point, basis.v)) > Scan::MIN_ALPHA)
          HS_EXPECT_TRUE(y >= bounds.y_min && y <= bounds.y_max);
      }
    }
  }
  HS_EXPECT_GT(linearized, 0);
}

/**
 * @brief Verifies the Intersection interval cull covers every interior pixel of
 *        a real leaf pair.
 * @details The last pose centers both polygons on +X, so their overlap
 *   straddles theta = 0 and each child can emit its span in a different wrap
 *   frame.
 */
inline void test_intersection_cull_covers_interior_over_polygon_pairs() {
  constexpr int W = 96, H = 48;
  using Poly = SDF::PlanarPolygon;

  struct Pose {
    math::Vector axis_a, axis_b;
    float radius_a, radius_b;
  };
  const Pose POSES[] = {
      {math::Vector(0, 0, 1), math::Vector(0.3f, 0.2f, 1.0f), 0.8f, 0.5f},
      {math::Vector(0, 1, 0), math::Vector(0.25f, 1.0f, -0.15f), 0.7f, 0.45f},
      {math::Vector(-0.4f, 0.6f, 0.7f), math::Vector(-0.2f, 0.75f, 0.6f), 0.9f,
       0.6f},
      {math::Vector(1, 0, 0), math::Vector(1.0f, 0.15f, 0.2f), 0.8f, 0.5f},
  };

  for (const Pose &pose : POSES) {
    math::Basis basis_a = math::make_basis(math::Quaternion(), pose.axis_a);
    math::Basis basis_b = math::make_basis(math::Quaternion(), pose.axis_b);
    Poly poly_a(
        Render::Polygon(basis_a, pose.radius_a / (math::PI_F / 2.0f), 6));
    Poly poly_b(Render::Polygon(basis_b, pose.radius_b / (math::PI_F / 2.0f), 5,
                                -0.4f));

    SDF::Intersection<Poly, Poly> both(poly_a, poly_b);
    expect_cull_covers_interior<W, H>(both, "intersection leaf pair");
    expect_cull_covers_painted<W, H>(both, "intersection leaf pair");
  }
}

/**
 * @brief Verifies the Subtract interval cull covers every interior pixel of a
 *        real leaf pair.
 * @details The last pose centers both on +X, so the minuend's spans straddle
 *   theta = 0.
 */
inline void test_subtract_cull_covers_interior_over_leaf_pairs() {
  constexpr int W = 96, H = 48;
  using Poly = SDF::PlanarPolygon;
  using Star = SDF::Star;

  struct Pose {
    math::Vector axis_a, axis_b;
    float radius_a; /**< Polygon circumradius in radians. */
    float radius_b; /**< Star tip radius, normalized (x PI/2 for radians). */
  };
  const Pose POSES[] = {
      {math::Vector(0, 0, 1), math::Vector(0.2f, 0.1f, 1.0f), 0.9f, 0.35f},
      {math::Vector(0, 1, 0), math::Vector(0.2f, 1.0f, -0.1f), 0.8f, 0.3f},
      {math::Vector(-0.4f, 0.6f, 0.7f), math::Vector(-0.3f, 0.65f, 0.7f), 1.0f,
       0.4f},
      {math::Vector(1, 0, 0), math::Vector(1.0f, 0.1f, 0.15f), 0.9f, 0.35f},
  };

  for (const Pose &pose : POSES) {
    math::Basis basis_a = math::make_basis(math::Quaternion(), pose.axis_a);
    math::Basis basis_b = math::make_basis(math::Quaternion(), pose.axis_b);
    Poly poly(Render::Polygon(basis_a, pose.radius_a / (math::PI_F / 2.0f), 6));
    Star star(Render::Star(basis_b, pose.radius_b, 5, -0.4f));

    SDF::Subtract<Poly, Star> carved(poly, star);
    expect_cull_covers_interior<W, H>(carved, "subtract leaf pair");
    expect_cull_covers_painted<W, H>(carved, "subtract leaf pair");
  }
}

/**
 * @brief Verifies the SmoothUnion interval cull covers every AA-fringe pixel of a
 *        real leaf pair.
 * @details The weld bulges the surface outside both children, so the cull rests
 *   on the k pad. The last pose
 *   centers both on +X so the padded spans straddle theta = 0.
 */
inline void test_smooth_union_cull_covers_fringe_over_leaf_pairs() {
  constexpr int W = 288, H = 144;
  using Poly = SDF::PlanarPolygon;

  struct Pose {
    math::Vector axis_a, axis_b;
    float radius_a, radius_b;
  };
  const Pose POSES[] = {
      {math::Vector(0, 0, 1), math::Vector(0.6f, 0.2f, 1.0f), 0.9f, 0.8f},
      {math::Vector(0, 0, 1), math::Vector(0.6f, 0.2f, 1.0f), 0.5f, 0.4f},
      {math::Vector(0, 1, 0), math::Vector(0.5f, 1.0f, -0.2f), 0.45f, 0.35f},
      {math::Vector(-0.4f, 0.6f, 0.7f), math::Vector(0.1f, 0.9f, 0.4f), 0.6f,
       0.5f},
      {math::Vector(1, 0, 0), math::Vector(1.0f, 0.35f, 0.2f), 0.5f, 0.4f},
  };

  for (const Pose &pose : POSES) {
    math::Basis basis_a = math::make_basis(math::Quaternion(), pose.axis_a);
    math::Basis basis_b = math::make_basis(math::Quaternion(), pose.axis_b);
    Poly poly_a(
        Render::Polygon(basis_a, pose.radius_a / (math::PI_F / 2.0f), 6));
    Poly poly_b(Render::Polygon(basis_b, pose.radius_b / (math::PI_F / 2.0f), 5,
                                -0.4f));

    SDF::SmoothUnion<Poly, Poly> welded(poly_a, poly_b, /*k=*/0.25f);
    expect_cull_covers_fringe<W, H>(welded, "smooth union leaf pair");
  }
}

/**
 * @brief Verifies the SmoothUnion cull scans the rows past both children's
 *        spans.
 * @details Welding a polygon to itself dilates the surface by k/6, beyond
 *   both child spans. The k-swept child spans cover those rows. A row past
 *   the blend reach stays culled.
 */
inline void test_smooth_union_scans_rows_past_both_children() {
  constexpr int W = 96, H = 48;
  math::init_geometry_luts<W, H>();
  using Poly = SDF::PlanarPolygon;
  math::Basis basis =
      math::make_basis(math::Quaternion(), math::Vector(0.2f, 1.0f, 0.1f));
  Poly poly(Render::Polygon(basis, /*radius=*/0.5f / (math::PI_F / 2.0f), 6));

  // k/6 = 0.2 rad of dilation, several pixel widths past the polygon's own cap.
  SDF::SmoothUnion<Poly, Poly> welded(poly, poly, /*k=*/1.2f);
  expect_cull_covers_interior<W, H>(welded, "smooth union self weld");

  SDF::SmoothUnion<Poly, Poly> tight(poly, poly, /*k=*/0.05f);
  const int far_row = poly.get_vertical_bounds<H>().y_max + 5;
  HS_EXPECT_LT(far_row, H);
  int spans = 0;
  bool handled = tight.get_horizontal_intervals<W, H>(
      far_row, [&](float, float) { ++spans; });
  HS_EXPECT_TRUE(handled);
  HS_EXPECT_EQ(spans, 0);
}

/**
 * @brief Verifies AngularRepeat around a non-Y axis culls in the full canvas, covering all copies.
 * @details A non-Y axis sweeps the folded copies through latitudes the
 *   un-repeated child never occupies, so get_vertical_bounds must fall back to
 *   the full canvas.
 */
inline void test_angular_repeat_non_y_axis_cull_covers_copies() {
  constexpr int W = 96, H = 48;
  SDF::Line ln(math::Vector(0.25f, 1, 0).normalized(),
               math::Vector(-0.25f, 1, 0).normalized(), /*thickness=*/0.12f);
  SDF::AngularRepeat<SDF::Line> rep(ln, /*reps=*/4, math::Vector(1, 0, 0));
  expect_cull_covers_interior<W, H>(rep, "angular repeat", false);
  expect_cull_covers_painted<W, H>(rep, "angular repeat", false);
}

/**
 * @brief Verifies Y-axis AngularRepeat preserves the child's row band and narrows columns.
 * @details A Y-axis fold shifts azimuth by a whole sector and holds latitude,
 *   so the child's spans replayed once per copy bound every copy.
 */
inline void test_angular_repeat_y_axis_cull_keeps_rows_narrows_columns() {
  constexpr int W = 288, H = 144;
  constexpr int REPS = 5;
  math::init_geometry_luts<W, H>();
  // Small star on the equator at azimuth 0, the sector the fold emits.
  math::Basis basis =
      math::make_basis(math::Quaternion(), math::Vector(1, 0, 0));
  SDF::Star star(Render::Star(basis, /*radius=*/0.15f, /*sides=*/5));
  SDF::AngularRepeat<SDF::Star> rep(star, REPS, math::Vector(0, 1, 0));
  expect_cull_covers_fringe<W, H>(rep, "angular repeat y axis");

  int spans = 0;
  bool handled =
      rep.get_horizontal_intervals<W, H>(H / 2, [&](float, float) { ++spans; });
  HS_EXPECT_TRUE(handled);
  HS_EXPECT_EQ(spans, REPS);

  std::vector<uint8_t> visited;
  cull_visited<W, H>(rep, visited);
  int visited_px = 0;
  for (uint8_t v : visited)
    visited_px += v;
  auto bounds = rep.get_vertical_bounds<H>();
  const auto child = star.get_vertical_bounds<H>();
  HS_EXPECT_EQ(bounds.y_min, child.y_min);
  HS_EXPECT_EQ(bounds.y_max, child.y_max);
  HS_EXPECT_GT(bounds.y_min, 0);
  HS_EXPECT_LT(bounds.y_max, H - 1);
  const int rows =
      std::min(H - 1, bounds.y_max) - std::max(0, bounds.y_min) + 1;
  HS_EXPECT_GT(rows, 0);
  // Five narrow copies cannot reach half the band a full-width scan visits.
  HS_EXPECT_LT(visited_px, rows * W / 2);
}

/**
 * @brief Verifies a slightly tilted fold axis forfeits the Y-fold cull.
 * @details The copies of a tilted fold drift in latitude and azimuth by the
 *   tilt, past what the fold slop pads, so the child's band and spans no longer
 *   bound them.
 */
inline void test_angular_repeat_tilted_axis_forfeits_cull() {
  constexpr int W = 288, H = 144;
  constexpr int REPS = 5;
  math::init_geometry_luts<W, H>();
  // Exceeds the Y-fold axis tolerance (`ANGULAR_REPEAT_Y_AXIS_TOL_SQ`).
  const float TILT = 5e-3f;
  SDF::Line ln(math::Vector(0.25f, 1, 0).normalized(),
               math::Vector(-0.25f, 1, 0).normalized(), /*thickness=*/0.12f);
  SDF::AngularRepeat<SDF::Line> rep(ln, REPS,
                                    math::Vector(TILT, 1, 0).normalized());
  auto bounds = rep.get_vertical_bounds<H>();
  HS_EXPECT_EQ(bounds.y_min, 0);
  HS_EXPECT_EQ(bounds.y_max, H - 1);
  expect_full_row_request<W, H>(rep, H / 2);
}

/**
 * @brief Verifies the arc-extrema cull widens phi to a Line's great-circle bulge.
 * @details The Line's two endpoints share a latitude but its great-circle arc
 *   bulges to a pole between them.
 */
inline void test_line_arc_bulge_cull_covers_interior() {
  constexpr int W = 96, H = 48;
  // Endpoints at phi≈0.4 either side of +Y; the arc bulges through the north
  // pole (phi=0), above either endpoint's latitude.
  SDF::Line ln(math::Vector(0, cosf(0.4f), sinf(0.4f)),
               math::Vector(0, cosf(0.4f), -sinf(0.4f)), /*thickness=*/0.15f);
  expect_cull_covers_interior<W, H>(ln, "line arc bulge");
  expect_cull_covers_painted<W, H>(ln, "line arc bulge");
}

/** @brief Face arc bounds retain northern, southern and endpoint extrema. */
inline void test_face_arc_extrema_bounds() {
  const double intervals[][2] = {
      {-0.9, 0.7},
      {0.1, 0.9},
      {-0.9, -0.1},
      {-1e-7, 0.6},
      {1e-7, 0.6},
      {-0.6, -1e-7},
      {-0.6, 1e-7},
      {2.4, 3.8},
      {std::numbers::pi - 1e-7, std::numbers::pi + 0.6},
      {std::numbers::pi + 1e-7, std::numbers::pi + 0.6},
      {std::numbers::pi - 0.6, std::numbers::pi - 1e-7},
      {std::numbers::pi - 0.6, std::numbers::pi + 1e-7}};
  for (double latitude : {0.005, 0.04, 0.3, 1.0, std::numbers::pi * 0.5 - 1e-4})
    for (double azimuth : {0.0, 0.37, 1.2, 2.8})
      for (const auto &interval : intervals) {
        const double first = interval[0], last = interval[1];
        auto point = [&](double t) {
          return math::Vector(
                     std::sin(azimuth) * std::cos(latitude) * std::cos(t) +
                         std::cos(azimuth) * std::sin(t),
                     std::sin(latitude) * std::cos(t),
                     std::cos(azimuth) * std::cos(latitude) * std::cos(t) -
                         std::sin(azimuth) * std::sin(t))
              .normalized();
        };
        double min_y = std::min(std::sin(latitude) * std::cos(first),
                                std::sin(latitude) * std::cos(last));
        double max_y = std::max(std::sin(latitude) * std::cos(first),
                                std::sin(latitude) * std::cos(last));
        if (first < 0.0 && last > 0.0)
          max_y = std::sin(latitude);
        if (first < std::numbers::pi && last > std::numbers::pi)
          min_y = -std::sin(latitude);
        for (bool reverse : {false, true}) {
          const math::Vector a = point(reverse ? last : first);
          const math::Vector b = point(reverse ? first : last);
          const math::Vector n = math::cross(a, b).normalized();
          float min_phi = math::fast_acos(std::max(a.y, b.y));
          float max_phi = math::fast_acos(std::min(a.y, b.y));
          SDF::PreparedFace::refine_phi_from_arc_extremum(n, a, b, min_phi,
                                                          max_phi);
          HS_EXPECT_NEAR(min_phi, std::acos(max_y), 2e-4);
          HS_EXPECT_NEAR(max_phi, std::acos(min_y), 2e-4);
        }
      }
}

/**
 * @brief Verifies the cull covers a Line whose antipodal endpoints select no arc.
 * @details With antipodal endpoints distance() measures the whole great
 *   circle, which the bounds must cover.
 */
inline void test_line_antipodal_cull_covers_interior() {
  const math::Vector A(-0.21973225f, -0.52185529f, -0.82424802f);
  const math::Vector B(0.21973109f, 0.52185678f, 0.82424736f);
  SDF::Line jittered(A, B, 0.01f);
  HS_EXPECT_GT(jittered.len, math::PI_F);
  const auto p = math::cross(jittered.n, A).normalized();
  SDF::DistanceResult result;
  jittered.distance(p, result);
  HS_EXPECT_LT(result.dist, 0.0f);
  constexpr int W = 96, H = 48;
  const math::Vector endpoint = math::Vector(0.4f, 0.6f, 0.69f).normalized();
  SDF::Line ln(endpoint, -endpoint, /*thickness=*/0.15f);
  expect_cull_covers_interior<W, H>(ln, "line antipodal", false);
  expect_cull_covers_painted<W, H>(ln, "line antipodal", false);
}

/**
 * @brief Verifies the cull covers a Line whose bounding cap radius exceeds pi,
 *        and its swept proxy.
 * @details A quarter arc with a stroke this wide gives half-length + thickness
 *   ≈ 3.39 rad, past the pi where cos turns back up.
 */
inline void test_line_thick_cap_past_pi_cull_covers_interior() {
  constexpr int W = 96, H = 48;
  SDF::Line ln(math::Vector(1, 0, 0), math::Vector(0, 0, 1),
               /*thickness=*/2.6f);
  expect_cull_covers_interior<W, H>(ln, "line thick cap", false);
  expect_cull_covers_painted<W, H>(ln, "line thick cap", false);
  const SDF::Line swept = ln.swept(0.05f);
  HS_EXPECT_LE(swept.cap.cos_radius, ln.cap.cos_radius);
  expect_cull_covers_interior<W, H>(swept, "swept line thick cap", false);
}

/** @brief Verifies swept_cap never shrinks a cap whose radius is pi. */
inline void test_swept_cap_keeps_full_sphere_cap() {
  const SDF::CapBounds cap =
      SDF::cap_bounds(math::Vector(0, 1, 0), math::PI_F, false);
  const SDF::CapBounds swept = SDF::swept_cap(cap, 0.05f);
  HS_EXPECT_LE(swept.cos_radius, cap.cos_radius);
  HS_EXPECT_NEAR(swept.cos_radius, -1.0f, 1e-6f);
}

/**
 * @brief Verifies the Ring interval cull covers interior pixels for thin rings
 *        whose band wraps a pole, where annular_band_spans merges the two
 *        arcs into one span.
 */
inline void test_ring_pole_wrap_cull_covers_interior() {
  constexpr int W = 256, H = 128;
  struct Cfg {
    float tilt, radius, thickness;
  };
  const Cfg CFGS[] = {
      {0.15f, 0.22f, 0.13f},
      {0.16f, 0.25f, 0.14f},
      {0.16f, 0.33f, 0.15f},
      {0.16f, 0.39f, 0.15f},
  };
  for (const Cfg &c : CFGS) {
    math::Basis basis_n =
        math::make_basis(math::Quaternion(), math::Vector(c.tilt, 1.0f, 0.0f));
    SDF::Ring ring_n(Render::Ring(basis_n, c.radius), c.thickness);
    expect_cull_covers_interior<W, H>(ring_n, "ring north pole");
    expect_cull_covers_painted<W, H>(ring_n, "ring north pole");

    math::Basis basis_s =
        math::make_basis(math::Quaternion(), math::Vector(c.tilt, -1.0f, 0.0f));
    SDF::Ring ring_s(Render::Ring(basis_s, c.radius), c.thickness);
    expect_cull_covers_interior<W, H>(ring_s, "ring south pole");
    expect_cull_covers_painted<W, H>(ring_s, "ring south pole");
  }
}

/**
 * @brief Verifies the DistortedRing cull drops no interior arc column under
 *        high-frequency centerline shifts with exact max_distortion bounds.
 * @details max_distortion widens the row/column/per-pixel reject bands; each
 *   shift_fn passes its exact analytic peak.
 */
inline void test_distorted_ring_cull_covers_interior_high_freq() {
  constexpr int W = 256, H = 128;
  struct Cfg {
    float amp;
    int harmonic;
    float phase_frac;
  };
  const Cfg CFGS[] = {
      {0.18f, 127, 0.5f / 256.0f},
      {0.20f, 255, 0.5f / 256.0f},
      {0.15f, 384, 0.25f / 256.0f},
      {0.22f, 200, 0.5f / 256.0f},
  };
  const math::Vector AXES[] = {math::Vector(0, 1, 0),
                               math::Vector(0.3f, 1.0f, 0.2f),
                               math::Vector(1, 0, 0)};
  for (const math::Vector &axis : AXES) {
    math::Basis basis = math::make_basis(math::Quaternion(), axis);
    for (const Cfg &c : CFGS) {
      float amp = c.amp;
      int harmonic = c.harmonic;
      float ph = c.phase_frac;
      auto shift = [amp, harmonic, ph](float t) {
        return amp * std::sin(2.0f * math::PI_F * (harmonic * t + ph));
      };
      SDF::DistortedRing ring(
          Render::DistortedRing(Render::Ring(basis, /*radius=*/0.6f), shift),
          /*thickness=*/0.12f, /*max_distortion=*/amp);
      expect_cull_covers_interior<W, H>(ring, "distorted ring");
      expect_cull_covers_painted<W, H>(ring, "distorted ring");

      // The knot overload's exact distance widens the interior toward the
      // band edges.
      constexpr int LUT_N = 256;
      float knots[LUT_N + 1];
      for (int k = 0; k <= LUT_N; ++k)
        knots[k] = shift(static_cast<float>(k % LUT_N) / LUT_N);
      SDF::KnotPrefilter poly_pf;
      SDF::DistortedRing poly(Render::Ring(basis, /*radius=*/0.6f),
                              /*thickness=*/0.12f, knots, LUT_N, poly_pf);
      expect_cull_covers_interior<W, H>(poly, "distorted polygon");
      expect_cull_covers_painted<W, H>(poly, "distorted polygon");
    }
  }

  constexpr int ASYM_LUT_N = 64;
  float asymmetric[ASYM_LUT_N + 1];
  for (int k = 0; k <= ASYM_LUT_N; ++k)
    asymmetric[k] =
        0.075f + 0.1f * sinf(6.0f * math::PI_F * (k % ASYM_LUT_N) / ASYM_LUT_N);
  math::Basis basis =
      math::make_basis(math::Quaternion(), math::Vector(0.3f, 1.0f, 0.2f));
  SDF::KnotPrefilter asymmetric_pf;
  SDF::DistortedRing asymmetric_ring(Render::Ring(basis, 0.6f), 0.08f,
                                     asymmetric, ASYM_LUT_N, asymmetric_pf);
  expect_cull_covers_interior<W, H>(asymmetric_ring, "asymmetric ring");
  expect_cull_covers_painted<W, H>(asymmetric_ring, "asymmetric ring");
}

/**
 * @brief Checks a regular face's interval cull against its antialiasing fringe.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @param sides Number of polygon sides.
 * @param rho Angular radius in radians.
 * @param axis Face center direction.
 * @return Number of paintable pixels.
 */
template <int W, int H>
inline int expect_face_cull_covers_fringe(int sides, float rho,
                                          const math::Vector &axis) {
  HS_CONTEXT("face fringe sides / rho mrad", sides,
             static_cast<int>(rho * 1000));
  const math::LatitudeGeometry GEOMETRY(H);
  math::Basis basis = math::make_basis(math::Quaternion(), axis);
  math::Vector verts3d[8];
  uint16_t idx[8];
  if (build_regular_face(basis, sides, rho, 0.0f, verts3d, idx) == 0)
    return 0;
  if (!math::TrigLUT<W, H>::initialized)
    math::TrigLUT<W, H>::init();
  SDF::FaceScratchBuffer scratch;
  SDF::PreparedFace face(std::span<const math::Vector>(verts3d, sides),
                         std::span<const uint16_t>(idx, sides), scratch,
                         GEOMETRY, H, nullptr, nullptr, SDF::BOUNDS_MARGIN);

  const auto bounds = face.get_vertical_bounds<H>();
  for (int y : {bounds.y_min - 1, bounds.y_max + 1}) {
    int emitted = 0;
    HS_EXPECT_TRUE((face.get_horizontal_intervals<W, H>(
        y, [&](float, float) { ++emitted; })));
    HS_EXPECT_EQ(emitted, 0);
  }

  return expect_cull_covers<W, H>(
             face, "face fringe", "paintable px",
             [](const auto &r, float width) { return r.dist < width; }, false)
      .selected;
}

/** @brief Clipped face construction preserves every paintable render-row pixel. */
inline void test_face_hemisphere_clip_covers_fringe() {
  constexpr int W = 288, H = 144;
  const math::LatitudeGeometry GEOMETRY(H);
  const float PIXEL_WIDTH = math::TWO_PI_F / W;
  const float BOUNDS_MARGIN = Scan::scan_bounds_margin<W>(0.0f);
  if (!math::TrigLUT<W, H>::initialized)
    math::TrigLUT<W, H>::init();
  int early_rejects = 0;
  int covered = 0;
  for (int sides : {3, 5, 8})
    for (float phi : {0.35f, 0.9f, 1.55f, 1.59f, 2.2f, 2.8f})
      for (float rho : {0.025f, 0.25f, 0.65f}) {
        HS_CONTEXT("hemisphere clip", sides);
        HS_CONTEXT("angles mrad", static_cast<int>(phi * 1000),
                   static_cast<int>(rho * 1000));
        const auto basis = math::make_basis(
            math::Quaternion(), math::Vector(sinf(phi), cosf(phi), 0));
        math::Vector vertices[8];
        uint16_t indices[8];
        build_regular_face(basis, sides, rho, 0.0f, vertices, indices);
        const auto verts = std::span<const math::Vector>(vertices, sides);
        const auto idx = std::span<const uint16_t>(indices, sides);
        SDF::FaceScratchBuffer reference_scratch;
        const SDF::PreparedFace reference(verts, idx, reference_scratch,
                                          GEOMETRY, H, nullptr, nullptr,
                                          BOUNDS_MARGIN);
        std::vector<uint8_t> reference_visited;
        cull_visited<W, H>(reference, reference_visited);
        std::vector<float> distances(W * H);
        for (int y = 0; y < H; ++y)
          for (int x = 0; x < W; ++x)
            distances[y * W + x] =
                SDF::distance_of(reference, math::pixel_to_vector<W, H>(x, y))
                    .dist;
        for (int margin : {0, 1, 3})
          for (int y_start = 0; y_start < H; y_start += 12) {
            const ClipRegion clip{.y_start = y_start,
                                  .y_end = y_start + 12,
                                  .x_start = 0,
                                  .x_end = W,
                                  .margin = margin,
                                  .w = W,
                                  .h = H};
            SDF::FaceScratchBuffer clipped_scratch;
            const SDF::PreparedFace clipped(verts, idx, clipped_scratch,
                                            GEOMETRY, H, &clip, nullptr,
                                            BOUNDS_MARGIN);
            const bool early_rejected = reference.phi_band_rejects(
                verts, idx, PreparedFaceTestAccess::build_geometry(reference),
                H, BOUNDS_MARGIN, &clip);
            early_rejects += early_rejected;
            std::vector<uint8_t> visited;
            cull_visited<W, H>(clipped, visited);
            for (int y = clip.render_y_start(); y < clip.render_y_end(); ++y)
              for (int x = 0; x < W; ++x) {
                const float distance = distances[y * W + x];
                if (distance >= PIXEL_WIDTH)
                  continue;
                HS_CONTEXT("clip rows", y_start, margin);
                HS_CONTEXT("clip pixel", x, y);
                ++covered;
                HS_EXPECT_TRUE(!early_rejected);
                HS_EXPECT_EQ(visited[y * W + x], reference_visited[y * W + x]);
                HS_EXPECT_TRUE(reference_visited[y * W + x]);
                HS_EXPECT_NEAR(
                    SDF::distance_of(clipped, math::pixel_to_vector<W, H>(x, y))
                        .dist,
                    distance, 1e-6f);
              }
          }
      }
  HS_EXPECT_GT(early_rejects, 100);
  HS_EXPECT_GT(covered, 10000);
}

/** @brief Pins azimuth culling to the columns emitted at a rounded boundary. */
inline void test_face_azimuth_cull_matches_boundary_column() {
  constexpr int W = 288, H = 144, Y = 72;
  const math::Vector verts[] = {math::Vector(1.0f, 0.1f, 0.0f).normalized(),
                                math::Vector(1.0f, -0.1f, 0.1f).normalized(),
                                math::Vector(1.0f, -0.1f, -0.1f).normalized()};
  const uint16_t INDICES[] = {0, 1, 2};
  SDF::FaceScratchBuffer scratch;
  SDF::PreparedFace face(verts, INDICES, scratch, math::LatitudeGeometry(H), H,
                         nullptr, nullptr, SDF::BOUNDS_MARGIN);
  std::array<float, H> pads;
  pads.fill(0.05f);
  SDF::Interval interval{0x1.e3930ap-1f, 1.1f};
  PreparedFaceTestAccess::intervals(face) =
      std::span<SDF::Interval>(&interval, 1);
  PreparedFaceTestAccess::full_width(face) = false;
  PreparedFaceTestAccess::y_min(face) = Y;
  PreparedFaceTestAccess::y_max(face) = Y;
  PreparedFaceTestAccess::build_azimuth_pads(face) = pads.data();
  int start = -1, end = -1;
  HS_EXPECT_TRUE((face.get_horizontal_intervals<W, H>(Y, [&](float a, float b) {
    start = static_cast<int>(a);
    end = static_cast<int>(b);
  })));
  HS_EXPECT_EQ(start, 40);
  HS_EXPECT_GT(end, start);
  ClipRegion clip{.y_start = Y,
                  .y_end = Y + 1,
                  .x_start = start,
                  .x_end = start + 1,
                  .margin = 0,
                  .w = W,
                  .h = H};
  HS_EXPECT_TRUE(!face.clip_rejects_azimuth(clip, Y, Y));
  clip.x_start = start - 1;
  clip.x_end = start;
  HS_EXPECT_TRUE(face.clip_rejects_azimuth(clip, Y, Y));
}

/** @brief Verifies Face culling includes the AA fringe near column boundaries. */
inline void test_face_cull_covers_aa_fringe() {
  constexpr int W = 256, H = 128;
  struct Cfg {
    int sides;
    float rho;
    math::Vector axis;
  };
  const Cfg CFGS[] = {
      {3, 0.15f, math::Vector(0, 0, 1)},
      {3, 0.30f, math::Vector(0, 0, 1)},
      {3, 0.48f, math::Vector(0, 0, 1)},
      {3, 0.18f, math::Vector(1, 0, 0)},
  };
  int total_paintable = 0;
  for (const Cfg &c : CFGS) {
    const int paintable =
        expect_face_cull_covers_fringe<W, H>(c.sides, c.rho, c.axis);
    HS_EXPECT_GT(paintable, 0);
    total_paintable += paintable;
  }
  HS_EXPECT_GT(total_paintable, 1000);
}

/** @brief Vertical bounds cover wide AA bands on tall, low-width grids. */
inline void test_face_vertical_margin_tracks_pixel_width() {
  constexpr int W = 64, H = 144;
  const float TILT = math::PI_F / 60.0f;
  const math::Vector axis(sinf(TILT) * cosf(0.37f), cosf(TILT),
                          sinf(TILT) * sinf(0.37f));
  const math::Basis basis = math::make_basis(math::Quaternion(), axis);
  math::Vector vertices[3];
  const uint16_t INDICES[] = {0, 1, 2};
  build_regular_face(basis, 3, 0.025f, 0.0f, vertices);
  SDF::FaceScratchBuffer original_scratch, widened_scratch;
  SDF::PreparedFace original(vertices, INDICES, original_scratch,
                             math::LatitudeGeometry(H), H, nullptr, nullptr,
                             SDF::BOUNDS_MARGIN);
  SDF::PreparedFace widened(vertices, INDICES, widened_scratch,
                            math::LatitudeGeometry(H), H, nullptr, nullptr,
                            Scan::scan_bounds_margin<W>(0.0f));
  const auto original_bounds = original.get_vertical_bounds<H>();
  const auto widened_bounds = widened.get_vertical_bounds<H>();
  int original_misses = 0;
  int covered = 0;
  for (int y = 0; y < H; ++y) {
    for (int x = 0; x < W; ++x) {
      const math::Vector point = math::pixel_to_vector<W, H>(x, y);
      if (SDF::distance_of(widened, point).dist >= math::TWO_PI_F / W)
        continue;
      ++covered;
      original_misses += y < original_bounds.y_min || y > original_bounds.y_max;
      HS_EXPECT_TRUE(y >= widened_bounds.y_min && y <= widened_bounds.y_max);
    }
  }
  HS_EXPECT_GT(covered, 0);
  HS_EXPECT_GT(original_misses, 0);

  SDF::FaceScratchBuffer shipping_scratch;
  SDF::PreparedFace shipping(vertices, INDICES, shipping_scratch,
                             math::LatitudeGeometry(H), H, nullptr, nullptr,
                             Scan::scan_bounds_margin<288>(0.0f));
  const auto shipping_bounds = shipping.get_vertical_bounds<H>();
  HS_EXPECT_EQ(shipping_bounds.y_min, original_bounds.y_min);
  HS_EXPECT_EQ(shipping_bounds.y_max, original_bounds.y_max);
}

/**
 * @brief Records the columns emitted by the fixed equatorial azimuth pad.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @param face Prepared face supplying the scan intervals.
 * @param visited Output flags in row-major order.
 */
template <int W, int H>
inline void face_fixed_pad_visited(const SDF::PreparedFace &face,
                                   std::vector<uint8_t> &visited) {
  const float PAD = SDF::face_azimuth_pad(W);
  scan_visited<W, H>(
      face.template get_vertical_bounds<H>(),
      [&](int, auto &&out) {
        if (PreparedFaceTestAccess::full_width(face))
          return false;
        for (const auto &iv : PreparedFaceTestAccess::intervals(face)) {
          out(floorf((iv.start - PAD) * W / math::TWO_PI_F),
              ceilf((iv.end + PAD) * W / math::TWO_PI_F));
        }
        return true;
      },
      visited);
}

/**
 * @brief Counts paintable pixels missed by fixed and per-row azimuth pads.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @param face Prepared face supplying the scan intervals.
 * @return Miss counts for the fixed pad and per-row pad, in order.
 */
template <int W, int H>
inline std::pair<int, int> face_fringe_misses(const SDF::PreparedFace &face) {
  if (!math::TrigLUT<W, H>::initialized)
    math::TrigLUT<W, H>::init();
  std::vector<uint8_t> fixed_visited;
  std::vector<uint8_t> widened_visited;
  face_fixed_pad_visited<W, H>(face, fixed_visited);
  cull_visited<W, H>(face, widened_visited);

  const float PIXEL_WIDTH = math::TWO_PI_F / W;
  int fixed_misses = 0;
  int widened_misses = 0;
  for (int y = 0; y < H; ++y) {
    for (int x = 0; x < W; ++x) {
      const math::Vector p = math::pixel_to_vector<W, H>(x, y);
      if (SDF::distance_of(face, p).dist >= PIXEL_WIDTH)
        continue;
      const size_t px = static_cast<size_t>(y) * W + x;
      fixed_misses += !fixed_visited[px];
      widened_misses += !widened_visited[px];
    }
  }
  return {fixed_misses, widened_misses};
}

/**
 * @brief The per-row azimuth pad covers every paintable fringe sample that a
 *        fixed equatorial pad misses across these poses.
 */
inline void test_face_latitude_pad_reduces_fringe_drops() {
  constexpr int W = 288, H = 144;
  const math::LatitudeGeometry GEOMETRY(H);
  struct Cfg {
    int sides;
    float rho;
    float phi;
  };
  const Cfg CFGS[] = {
      {3, 0.14f, 2.58f}, {3, 0.14f, 2.76f}, {3, 0.20f, 2.38f},
      {3, 0.20f, 2.58f}, {3, 0.26f, 2.76f}, {3, 0.26f, 0.38f},
      {3, 0.26f, 0.56f}, {5, 0.14f, 0.38f}, {4, 0.20f, 0.38f},
      {3, 0.08f, 0.38f},
  };
  int fixed_misses = 0;
  for (const Cfg &cfg : CFGS) {
    const float theta = 0.31f * cfg.sides + 1.7f * cfg.rho + 0.23f * cfg.phi;
    const math::Vector axis(sinf(cfg.phi) * cosf(theta), cosf(cfg.phi),
                            sinf(cfg.phi) * sinf(theta));
    math::Basis basis = math::make_basis(math::Quaternion(), axis);
    math::Vector verts[6];
    uint16_t idx[6];
    build_regular_face(basis, cfg.sides, cfg.rho, 0.0f, verts, idx);
    SDF::FaceScratchBuffer scratch;
    SDF::PreparedFace face(std::span<const math::Vector>(verts, cfg.sides),
                           std::span<const uint16_t>(idx, cfg.sides), scratch,
                           GEOMETRY, H, nullptr, nullptr, SDF::BOUNDS_MARGIN);
    const auto misses = face_fringe_misses<W, H>(face);
    HS_EXPECT_EQ(misses.second, 0);
    fixed_misses += misses.first;
  }
  HS_EXPECT_GT(fixed_misses, 0);
}

/**
 * @brief Rasterizes a wedge face apexed on a pole and compares it against a
 *        full-canvas distance scan.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @param pole_y +1 for the north pole, -1 for the south pole.
 * @return Count of pixels the scan expects painted.
 * @details The apex projects onto a polygon vertex, so the face classifies as
 *   PoleHit::BOUNDARY. The expectation checks coverage above twice Scan::MIN_ALPHA,
 *   including the AA fringe approaching the apex.
 */
template <int W, int H>
inline int expect_pole_vertex_face_matches_full_scan(float pole_y) {
  const math::LatitudeGeometry GEOMETRY(H);
  constexpr int N_VERTS = 4;
  const float RHO = 0.7f;

  math::Vector verts[N_VERTS];
  uint16_t idx[N_VERTS];
  verts[0] = math::Vector(0, pole_y, 0);
  for (int i = 1; i < N_VERTS; ++i) {
    const float a = pole_y * 0.55f * static_cast<float>(i - 2);
    verts[i] = math::Vector(sinf(RHO) * cosf(a), pole_y * cosf(RHO),
                            sinf(RHO) * sinf(a));
  }
  for (int i = 0; i < N_VERTS; ++i)
    idx[i] = static_cast<uint16_t>(i);

  SDF::FaceScratchBuffer scratch;
  SDF::PreparedFace face(std::span<const math::Vector>(verts, N_VERTS),
                         std::span<const uint16_t>(idx, N_VERTS), scratch,
                         GEOMETRY, H, nullptr, nullptr, SDF::BOUNDS_MARGIN);
  // Pins the setup on the BOUNDARY branch: !full_width alone also holds for a
  // face that misses the pole entirely.
  const float inv_c = 1.0f / std::abs(face.centroid().y);
  const float sgn = face.centroid().y > 0 ? 1.0f : -1.0f;
  HS_EXPECT_TRUE(face.pole_hit(sgn * face.tangent_u().y * inv_c,
                               sgn * face.tangent_w().y * inv_c) ==
                 SDF::PreparedFace::PoleHit::BOUNDARY);
  HS_EXPECT_TRUE(!PreparedFaceTestAccess::full_width(face));

  hs_test::StubEffect fx(W, H);
  Pipeline<W, H> pipeline;
  {
    Canvas canvas(fx);
    auto shader = [](const math::Vector &, Fragment &f) {
      f.color = Color4(Pixel(60000, 60000, 60000), 1.0f);
    };
    Scan::rasterize_face<W, H>(pipeline, canvas, face, shader);
  }
  fx.advance_display();

  const float PIXEL_WIDTH = 2.0f * math::PI_F / W;
  int painted = 0;
  for (int y = 0; y < H; ++y) {
    for (int x = 0; x < W; ++x) {
      const math::Vector p = math::pixel_to_vector<W, H>(x, y);
      const float d = SDF::distance_of(face, p).dist;
      const Pixel px = fx.get_pixel(x, y);
      const bool lit = px.r != 0 || px.g != 0 || px.b != 0;
      if (d >= PIXEL_WIDTH) {
        HS_EXPECT_TRUE(!lit);
        continue;
      }
      const float alpha = Scan::solid_coverage(d, PIXEL_WIDTH);
      if (alpha > 2.0f * Scan::MIN_ALPHA) {
        ++painted;
        HS_EXPECT_TRUE(lit);
      }
    }
  }
  return painted;
}

/** @brief Covers the pole-boundary classification and its per-row raster at both poles. */
inline void test_face_pole_vertex_matches_full_scan() {
  constexpr int W = 96, H = 64;
  const int north = expect_pole_vertex_face_matches_full_scan<W, H>(1.0f);
  const int south = expect_pole_vertex_face_matches_full_scan<W, H>(-1.0f);
  HS_EXPECT_GT(north, 100);
  HS_EXPECT_GT(south, 100);
}

/** @brief Inverted fills scan every row and retain their entire AA fringe. */
inline void test_inverted_fill_scans_full_sphere() {
  const math::Basis basis = equator_basis();
  constexpr float RADIUS = 1.5f;
  const auto check = [&](const auto &shape, const char *label) {
    HS_CONTEXT(label);
    const auto bounds = shape.template get_vertical_bounds<144>();
    HS_EXPECT_EQ(bounds.y_min, 0);
    HS_EXPECT_EQ(bounds.y_max, 143);
    expect_full_row_request<288, 144>(shape, 72);
    expect_cull_covers_fringe<288, 144>(shape, label, false);
  };
  check(SDF::SphericalPolygon(Render::Polygon(basis, RADIUS, 5)),
        "spherical polygon");
  check(SDF::Star(Render::Star(basis, RADIUS, 5)), "star");
  check(SDF::PlanarPolygon(Render::Polygon(basis, RADIUS, 6)),
        "planar polygon");
  check(SDF::Flower(Render::Flower(basis, RADIUS, 6)), "flower");
}

/** @brief Non-coaxial union intervals retain painted fringe across the seam. */
inline void test_union_noncoaxial_fringe() {
  for (const math::Vector axis :
       {math::X_AXIS, math::Z_AXIS, math::Vector(1, 0.2f, 0.1f).normalized()}) {
    const auto basis = math::make_basis(math::Quaternion(), axis);
    const auto other =
        math::make_basis(math::make_rotation(math::Y_AXIS, 0.4f), axis);
    const SDF::SphericalPolygon polygon(Render::Polygon(basis, 0.5f, 5));
    const SDF::Star star(Render::Star(other, 0.6f, 5));
    expect_cull_covers_fringe<96, 48>(SDF::Union(polygon, star),
                                      "non-coaxial union");
  }
}

} // namespace hs_test::sdf_tests
