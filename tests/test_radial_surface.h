/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file test_radial_surface.h
 * @brief First-arrival queries against independent swept-edge intersections. */

#include "core/render/plot/contour_layout.h"
#include "core/render/plot/shapes.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cfloat>
#include <cmath>
#include <vector>
#include <numbers>
#include "core/render/scan/radial_surface.h"
#include "core/render/scan/radial_surface_edge_aa.h"
#include "core/render/scan/radial_surface_math.h"
#include "core/render/scan/radial_surface_renderer.h"
#include "core/render/scan/radial_surface_boundary.h"
#include "tests/test_harness.h"
#include "tests/test_fixture.h"

namespace hs_test::radial_surface_tests {

using Surface = Scan::RadialSurface<64, 9>;

/** @brief First-arrival grayscale ramp for a configured interval count. */
inline auto arrival_ramp(int intervals, bool inverted = false) {
  return [intervals, inverted](const auto &hit) {
    const float q = (hit.interval + hit.fraction) / intervals;
    const float value = inverted ? 1 - q : q;
    return Scan::SurfaceColor{value, value, value};
  };
}

/** @brief Sweep knot at a polar radius and unwrapped phase.
 * @tparam Knot `RadialSurface` knot type.
 * @param radius Multiplier magnitude.
 * @param phase Unwrapped argument, radians.
 * @return Knot whose components share @p phase. */
template <typename Knot> inline Knot polar_knot(float radius, float phase) {
  return {radius * cosf(phase), radius * sinf(phase), phase};
}

/** @brief Half-turn sine phase sweep over the screen-balanced radii.
 * @tparam N Interval count.
 * @param offset Sine argument at the center knot, radians.
 * @return Knots from the center to radius pi / 2. */
template <int N>
inline std::array<Surface::Knot, N + 1> balanced_sine_sweep(float offset) {
  std::array<Surface::Knot, N + 1> knots;
  for (int i = 0; i <= N; ++i) {
    const float u = float(i) / N;
    knots[i] = polar_knot<Surface::Knot>(
        math::PI_F * Plot::screen_balanced_radius_t(.5f * u),
        sinf(math::PI_F * u + offset));
  }
  return knots;
}

/** @brief Double-precision chart point for the independent intersection oracle. */
struct ReferencePoint {
  double x, y;
};

/** @param a,b Chart vectors.
 * @return Signed determinant. */
inline double reference_cross(ReferencePoint a, ReferencePoint b) {
  return a.x * b.y - a.y * b.x;
}

/** @param c Similarity multiplier.
 * @param v Unit-star vertex.
 * @return Vertex after the similarity transform. */
inline ReferencePoint reference_multiply(Surface::Knot c, ReferencePoint v) {
  return {c.real * v.x - c.imag * v.y, c.imag * v.x + c.real * v.y};
}

/** @brief Computes a midpoint area-quadrature color reference.
 * @tparam Shade First-arrival shader.
 * @param surface Prepared radial surface.
 * @param p Pixel center in chart coordinates.
 * @param dx,dy Full pixel footprint axes.
 * @param n Samples along each footprint axis.
 * @param shade Maps a first arrival to its color.
 * @return Mean red channel over the footprint. */
template <typename Shade>
inline double area_reference(const Surface &surface, Surface::Point p,
                             Surface::Point dx, Surface::Point dy, int n,
                             const Shade &shade) {
  double total = 0;
  for (int y = 0; y < n; ++y)
    for (int x = 0; x < n; ++x) {
      const float u = (x + .5f) / n - .5f, v = (y + .5f) / n - .5f;
      const Surface::Point q{p.x + u * dx.x + v * dy.x,
                             p.y + u * dx.y + v * dy.y};
      const auto hit = surface.template sample<false, true, false>(
          q, Scan::radial_atan2(q.y, q.x));
      total += hit.found() ? shade(hit).r : 0;
    }
  return total / (n * n);
}

/** @brief Finds the first point on any swept edge without angular sectors.
 * @param p Chart point.
 * @param knots Similarity knots from the first swept frame.
 * @param sides Outer tip count.
 * @param ratio Inner-to-outer radius ratio.
 * @return Earliest knot coordinate, or -1 for an uncovered point. */
inline double reference_hit(ReferencePoint p,
                            std::span<const Surface::Knot> knots, int sides,
                            double ratio) {
  constexpr double TAU = 2.0 * std::numbers::pi;
  for (size_t i = 0; i + 1 < knots.size(); ++i) {
    double earliest = 2.0;
    for (int edge = 0; edge < 2 * sides; ++edge) {
      const double angle_a = TAU * edge / (2 * sides);
      const double angle_b = TAU * (edge + 1) / (2 * sides);
      const double ra = (edge & 1) ? ratio : 1.0;
      const double rb = (edge & 1) ? 1.0 : ratio;
      const ReferencePoint unit_a{ra * std::cos(angle_a),
                                  ra * std::sin(angle_a)};
      const ReferencePoint unit_b{rb * std::cos(angle_b),
                                  rb * std::sin(angle_b)};
      const auto a = reference_multiply(knots[i], unit_a);
      const auto b = reference_multiply(knots[i], unit_b);
      const auto end_a = reference_multiply(knots[i + 1], unit_a);
      const auto end_b = reference_multiply(knots[i + 1], unit_b);
      const ReferencePoint da{end_a.x - a.x, end_a.y - a.y};
      const ReferencePoint e{b.x - a.x, b.y - a.y};
      const ReferencePoint de{end_b.x - end_a.x - e.x, end_b.y - end_a.y - e.y};
      const ReferencePoint pa{p.x - a.x, p.y - a.y};
      const double c = reference_cross(pa, e);
      const double l = reference_cross(pa, de) - reference_cross(da, e);
      const double q = -reference_cross(da, de);
      std::array<double, 2> roots{-1, -1};
      if (std::abs(q) < 1e-25) {
        if (l != 0)
          roots[0] = -c / l;
      } else {
        const double discriminant = l * l - 4 * q * c;
        if (discriminant >= 0) {
          roots[0] = (-l - std::sqrt(discriminant)) / (2 * q);
          roots[1] = (-l + std::sqrt(discriminant)) / (2 * q);
        }
      }
      for (double t : roots) {
        if (t < -1e-8 || t > 1 + 1e-8)
          continue;
        const ReferencePoint edge_at_root{e.x + t * de.x, e.y + t * de.y};
        const double length2 =
            edge_at_root.x * edge_at_root.x + edge_at_root.y * edge_at_root.y;
        if (length2 < 1e-24)
          continue;
        const double u = ((pa.x - t * da.x) * edge_at_root.x +
                          (pa.y - t * da.y) * edge_at_root.y) /
                         length2;
        if (u >= -1e-8 && u <= 1 + 1e-8)
          earliest = std::min(earliest, std::clamp(t, 0.0, 1.0));
      }
    }
    if (earliest <= 1)
      return double(i) + earliest;
  }
  return -1;
}

/** @brief Largest disagreement between two queries about one root's fraction.
 * @param hit Query result carrying the edge normal and predicate slope.
 * @param p Chart point.
 * @return Zero in IEEE builds, where every query evaluates the edge predicate
 * with the same operations. Under fast-math, four ulps of the predicate's
 * largest term |p|·|normal| over its interval slope: reassociation perturbs
 * the predicate by ulps of that term per call site, and the root moves by the
 * perturbation over the slope. */
inline float root_rounding_tolerance(const Surface::Hit &hit,
                                     Surface::Point p) {
#if defined(HS_TEST_FAST_MATH)
  const float term =
      sqrtf(p.x * p.x + p.y * p.y) *
      sqrtf(hit.normal.x * hit.normal.x + hit.normal.y * hit.normal.y);
  return term > 0.0f ? 4.0f * FLT_EPSILON * term / fabsf(hit.derivative) : 0.0f;
#else
  (void)hit;
  (void)p;
  return 0.0f;
#endif
}

/** @brief A tip sweep covers points outside both endpoint stars. */
inline void test_radial_surface_tip_sweep() {
  ScratchScope scope(scratch_arena_a);
  Surface surface;
  const std::array<Surface::Knot, 2> knots{
      Surface::Knot{cosf(-.1f), sinf(-.1f), -.1f},
      Surface::Knot{cosf(.1f), sinf(.1f), .1f}};
  surface.prepare(scratch_arena_a, 7, .382f, knots);
  HS_EXPECT_FALSE(surface.strictly_increasing_radius());
  Surface::Stats stats;
  const auto hit = surface.sample<true>({.99f, 0}, 0, 0, &stats);
  const auto expected = reference_hit({.99f, 0}, knots, 7, .382f);
  HS_EXPECT_TRUE(hit.found());
  HS_EXPECT_NEAR(hit.fraction, expected, 2e-5);
  HS_EXPECT_EQ(stats.intervals, 1u);
  HS_EXPECT_EQ(stats.events, 1u);
  HS_EXPECT_EQ(stats.roots, 1u);
  HS_EXPECT_GT(hit.fraction, 0.0f);
  HS_EXPECT_LT(hit.fraction, .5f);
}

/** @brief A descending root survives cancellation at the start edge. */
inline void test_radial_surface_descending_root_cancellation() {
  ScratchScope scope(scratch_arena_a);
  Surface surface;
  const float PHASE = -0.3f;
  const std::array knots{
      Surface::Knot{1, 0, 0},
      Surface::Knot{30 * cosf(PHASE), 30 * sinf(PHASE), PHASE}};
  surface.prepare(scratch_arena_a, 4, 0.01f, knots);
  const auto vertex = surface.vertex(0);
  const auto edge = surface.edge(0);
  Surface::Point p{vertex.x + 0.5f * edge.x, vertex.y + 0.5f * edge.y};
  const ReferencePoint delta{double(knots[1].real) - 1, knots[1].imag};
  const ReferencePoint edge_delta{delta.x * edge.x - delta.y * edge.y,
                                  delta.y * edge.x + delta.x * edge.y};
  const double determinant =
      reference_cross({vertex.x, vertex.y}, {edge.x, edge.y});
  const double quadratic =
      determinant * (delta.x * delta.x + delta.y * delta.y);
  for (int i = 0; i < 64; ++i)
    p.x = nextafterf(p.x, 0.0f);
  int descending = 0;
  for (int i = 0; i < 256; ++i) {
    const auto hit = surface.sample<false, false, false>(p, atan2f(p.y, p.x));
    HS_EXPECT_TRUE(hit.found());
    if (hit.fraction > 0.001f) {
      const double value =
          reference_cross({p.x, p.y}, {edge.x, edge.y}) - determinant;
      const double linear =
          reference_cross({p.x, p.y}, edge_delta) - 2 * determinant * delta.x;
      const double expected =
          (linear + std::sqrt(linear * linear + 4 * quadratic * value)) /
          (2 * quadratic);
      HS_EXPECT_NEAR(hit.fraction, expected, 1e-6);
      ++descending;
    }
    p.x = nextafterf(p.x, 2.0f);
  }
  HS_EXPECT_GT(descending, 0);
}

/** @brief Rotating contour gradients match central differences of arrival fraction. */
inline void test_radial_surface_fraction_gradient() {
  ScratchScope scope(scratch_arena_a);
  Surface surface;
  std::array<Surface::Knot, 9> knots;
  for (int i = 0; i <= 8; ++i) {
    const float radius = i / 8.0f;
    const float phase = sinf(math::PI_F * radius + .4f);
    knots[i] = polar_knot<Surface::Knot>(radius, phase);
  }
  surface.prepare(scratch_arena_a, 7, .382f, knots);
  constexpr float STEP = .002f;
  std::vector<double> errors;
  auto sample = [&](Surface::Point point) {
    return surface.sample(point, atan2f(point.y, point.x));
  };
  for (int y = -40; y <= 40; ++y)
    for (int x = -40; x <= 40; ++x) {
      const Surface::Point point{x * .025f, y * .025f};
      const auto hit = sample(point);
      if (!hit.found() || hit.fraction < .1f || hit.fraction > .9f ||
          fabsf(hit.derivative) < 1e-5f)
        continue;
      const std::array adjacent{
          sample({point.x - STEP, point.y}), sample({point.x + STEP, point.y}),
          sample({point.x, point.y - STEP}), sample({point.x, point.y + STEP})};
      if (!std::all_of(adjacent.begin(), adjacent.end(),
                       [&](const auto &neighbor) {
                         return neighbor.interval == hit.interval &&
                                neighbor.edge == hit.edge;
                       }))
        continue;
      const double gx =
          (adjacent[1].fraction - adjacent[0].fraction) / (2 * STEP);
      const double gy =
          (adjacent[3].fraction - adjacent[2].fraction) / (2 * STEP);
      const double magnitude = std::max(1e-6, std::hypot(gx, gy));
      errors.push_back(std::hypot(hit.gradient.x - gx, hit.gradient.y - gy) /
                       magnitude);
      HS_EXPECT_NEAR(hit.gradient.x, -hit.normal.x / hit.derivative,
                     1e-5f * std::max(1.0f, fabsf(hit.gradient.x)));
      HS_EXPECT_NEAR(hit.gradient.y, -hit.normal.y / hit.derivative,
                     1e-5f * std::max(1.0f, fabsf(hit.gradient.y)));
    }
  HS_EXPECT_MIN_SIZE_OR_RETURN(errors, 101);
  std::sort(errors.begin(), errors.end());
  std::printf("  fraction gradient median %.8g p99 %.8g samples %zu\n",
              errors[errors.size() / 2], errors[errors.size() * 99 / 100],
              errors.size());
  HS_EXPECT_LT(errors[errors.size() / 2], .001);
  HS_EXPECT_LT(errors[errors.size() * 99 / 100], 0.01f);
}

/** @brief Degenerate intervals retain membership and finite first arrivals. */
inline void test_radial_surface_degenerate_intervals() {
  ScratchScope scope(scratch_arena_a);
  Surface surface;
  std::array<Surface::Knot, 2> knots{Surface::Knot{0, 0, 0},
                                     Surface::Knot{1, 0, 0}};
  surface.prepare(scratch_arena_a, 7, .382f, knots);
  const auto half = surface.sample({.5f, 0}, 0);
  HS_EXPECT_TRUE(half.found());
  HS_EXPECT_NEAR(half.fraction, .5f, 2e-6);
  HS_EXPECT_NEAR(half.gradient.x, 1.0f, 2e-5);
  HS_EXPECT_TRUE(surface.sample({0, 0}, 0).found());
  HS_EXPECT_FALSE(surface.sample({1.01f, 0}, 0).found());
  knots[0] = knots[1];
  surface.set_knots(knots);
  HS_EXPECT_TRUE(surface.sample({.1f, .1f}, math::PI_F / 4).found());
  HS_EXPECT_FALSE(surface.sample({2, 0}, 0).found());
  HS_EXPECT_FALSE(surface.sample({.1f, 0}, 0, 1).found());
  Surface thin;
  const std::array TINY_KNOTS{Surface::Knot{0, 0, 0},
                              Surface::Knot{1e-10f, 0, 0}};
  thin.prepare(scratch_arena_a, 7, 1e-30f, TINY_KNOTS);
  const std::array tiny_hits{thin.sample<false, true, false>({5e-11f, 0}, 0),
                             thin.sample<false, false, false>({5e-11f, 0}, 0)};
  for (const auto &hit : tiny_hits) {
    HS_EXPECT_TRUE(hit.found());
    HS_EXPECT_TRUE(std::isfinite(hit.fraction));
    HS_EXPECT_GE(hit.fraction, 0.0f);
    HS_EXPECT_LE(hit.fraction, 1.0f);
  }
  Surface near_corner;
  constexpr float RADIUS = 1e-13f, PHASE = 1e-20f;
  const std::array corner_knots{
      Surface::Knot{RADIUS, 0, 0},
      Surface::Knot{2 * RADIUS, 2 * RADIUS * PHASE, PHASE}};
  near_corner.prepare(scratch_arena_a, 7, .382f, corner_knots);
  const auto corner_hit =
      near_corner.sample<false, true, false>({1.5f * RADIUS, 0}, 0);
  HS_EXPECT_TRUE(corner_hit.found());
  HS_EXPECT_TRUE(std::isfinite(corner_hit.fraction));
  HS_EXPECT_GE(corner_hit.fraction, 0.0f);
  HS_EXPECT_LE(corner_hit.fraction, 1.0f);
}

/** @brief Coarse rejection retains fine radial bulges and intersecting disks. */
inline void test_radial_surface_block_bounds() {
  ScratchScope scope(scratch_arena_a);
  std::array<Surface::Knot, 9> knots;
  for (int i = 0; i <= 8; ++i)
    knots[size_t(i)] = {1.0f + .01f * (1.0f - std::abs(i - 4) / 4.0f), 0, 0};
  Surface surface;
  surface.prepare(scratch_arena_a, 7, .382f, knots);
  const auto a = surface.vertex(0), b = surface.vertex(1);
  const Surface::Point edge{b.x - a.x, b.y - a.y};
  const float length = sqrtf(edge.x * edge.x + edge.y * edge.y);
  const Surface::Point center{.5f * (a.x + b.x), .5f * (a.y + b.y)};
  const Surface::Point bulge{center.x * 1.005f, center.y * 1.005f};
  const float theta = atan2f(bulge.y, bulge.x);
  HS_EXPECT_EQ(surface.skip_outside(bulge, 0, 0), 0);
  const auto hit = surface.sample(bulge, theta);
  const double expected = reference_hit({bulge.x, bulge.y}, knots, 7, .382f);
  HS_EXPECT_TRUE(hit.found());
  HS_EXPECT_NEAR(float(hit.interval) + hit.fraction, expected, 1e-4);
  for (auto &k : knots)
    k = {1, 0, 0};
  surface.set_knots(knots);
  const Surface::Point near{center.x + .01f * edge.y / length,
                            center.y - .01f * edge.x / length};
  constexpr int INTERVALS = int(knots.size()) - 1;
  const auto block_end = [=](int interval) {
    return std::min((interval / Surface::BLOCK_INTERVALS + 1) *
                        Surface::BLOCK_INTERVALS,
                    INTERVALS);
  };
  HS_EXPECT_EQ(surface.skip_outside(near, .02f, 0), 0);
  HS_EXPECT_EQ(surface.skip_outside(near, .001f, 0), block_end(0));
  HS_EXPECT_EQ(surface.skip_outside(near, .001f, 3), block_end(3));
  HS_EXPECT_EQ(surface.skip_outside(near, .001f, INTERVALS), INTERVALS);
  HS_EXPECT_EQ(surface.skip_outside({0, 0}, .02f, 0), 0);
  HS_EXPECT_EQ(surface.skip_outside({2, 0}, .02f, 0), block_end(0));
}

/** @brief Sector-rejected scans match all swept-edge roots in either turn. */
inline void test_radial_surface_matches_all_edges() {
  ScratchScope scope(scratch_arena_a);
  constexpr int N = 64;
  auto *knots = scratch_arena_a.allocate_n<Surface::Knot>(N + 1);
  Surface surface;
  surface.bind(scratch_arena_a, 7, .382f, N);
  float worst = 0;
  uint64_t coarse_checks = 0, skipped = 0, fine_visits = 0;
  uint64_t bounded_checks = 0, bounded_skipped = 0, bounded_fine = 0;
  for (float direction : {-1.0f, 1.0f}) {
    for (int i = 0; i <= N; ++i) {
      const float radius = float(i) / N;
      const float phase = direction * sinf(3.0f * radius + .4f);
      knots[i] = polar_knot<Surface::Knot>(radius, phase);
    }
    surface.set_knots({knots, N + 1});
    for (int angle = 0; angle < 97; ++angle) {
      const float theta = (angle + .371f) * math::TWO_PI_F / 97;
      for (int radius = 0; radius < 25; ++radius) {
        const float rho = (radius + .217f) / 25;
        const Surface::Point p{rho * cosf(theta), rho * sinf(theta)};
        const double expected =
            reference_hit({p.x, p.y}, {knots, N + 1}, 7, .382f);
        Surface::Stats stats;
        const auto hit = surface.sample<true>(p, theta, 0, &stats);
        const float root_tolerance = root_rounding_tolerance(hit, p);
        const auto unskipped = surface.sample<false, false>(p, theta);
        const auto parameter_only =
            surface.sample<false, true, false>(p, theta);
        HS_EXPECT_EQ(parameter_only.interval, hit.interval);
        HS_EXPECT_NEAR(parameter_only.fraction, hit.fraction, root_tolerance);
        HS_EXPECT_EQ(parameter_only.edge, hit.edge);
        Surface::Stats bounded_stats;
        const auto bounded =
            surface.sample<true>(p, theta, int(rho * N), &bounded_stats);
        coarse_checks += stats.coarse_checks;
        skipped += stats.skipped;
        fine_visits += stats.intervals;
        bounded_checks += bounded_stats.coarse_checks;
        bounded_skipped += bounded_stats.skipped;
        bounded_fine += bounded_stats.intervals;
        HS_EXPECT_EQ(hit.found(), expected >= 0);
        HS_EXPECT_EQ(hit.found(), bounded.found());
        HS_EXPECT_EQ(hit.interval, unskipped.interval);
        HS_EXPECT_NEAR(hit.fraction, unskipped.fraction, root_tolerance);
        HS_EXPECT_LE(stats.intervals, uint32_t(N));
        HS_EXPECT_LE(stats.roots, 1u);
        if (hit.found() && expected >= 0) {
          const float error =
              fabsf(float(hit.interval) + hit.fraction - float(expected));
          worst = std::max(worst, error);
          HS_EXPECT_LE(error, 2e-3f);
          HS_EXPECT_EQ(hit.interval, bounded.interval);
          HS_EXPECT_NEAR(hit.fraction, bounded.fraction,
                         std::max(1e-6f, root_tolerance));
        }
      }
    }
  }
  std::printf("  radial surface worst knot-coordinate error %.9f\n", worst);
  std::printf("  radial blocks: checks=%llu skipped=%llu fine=%llu\n",
              static_cast<unsigned long long>(coarse_checks),
              static_cast<unsigned long long>(skipped),
              static_cast<unsigned long long>(fine_visits));
  std::printf("  radius-bounded blocks: checks=%llu skipped=%llu fine=%llu\n",
              static_cast<unsigned long long>(bounded_checks),
              static_cast<unsigned long long>(bounded_skipped),
              static_cast<unsigned long long>(bounded_fine));
  HS_EXPECT_GT(skipped, fine_visits);
  HS_EXPECT_LT(bounded_fine, fine_visits);
}

/** @brief Chart-angle error across the float range and octant boundaries. */
inline void test_radial_surface_atan2() {
  double maximum = 0;
  float worst_x = 0, worst_y = 0;
  uint32_t failures = 0, cases = 0;
  auto check = [&](float y, float x) {
    const float actual = Scan::radial_atan2(y, x);
    const double expected = std::atan2(double(y), double(x));
    const double error = std::abs(double(actual) - expected);
    if (!std::isfinite(actual) || error > 5e-7)
      ++failures;
    if (error > maximum) {
      maximum = error;
      worst_x = x;
      worst_y = y;
    }
    ++cases;
  };
  for (int x = -150; x <= 150; ++x)
    for (int y = -150; y <= 150; ++y)
      check(y / 37.0f, x / 53.0f);
  hs::Pcg32 random(0x7319acbd);
  auto next_float = [&] {
    uint32_t bits = random();
    if ((bits & 0x7f800000u) == 0x7f800000u)
      bits ^= 0x00800000u;
    return std::bit_cast<float>(bits);
  };
  for (int i = 0; i < 500000; ++i) {
    const float x = next_float(), y = next_float();
    check(y, x);
  }
  for (float ratio : {0.0f, .4142135623730950488f, 1.0f})
    for (int exponent = -120; exponent <= 120; ++exponent)
      for (int dx : {-1, 1})
        for (int dy : {-1, 1}) {
          const float scale = std::ldexp(1.0f, exponent);
          const float base = ratio * scale;
          for (float small : {base, std::nextafter(base, 0.0f),
                              std::nextafter(base, INFINITY)}) {
            check(dy * small, dx * scale);
            check(dy * scale, dx * small);
          }
        }
  for (float x : {-0.0f, 0.0f, -1.0f, 1.0f})
    for (float y : {-0.0f, 0.0f}) {
      const float actual = Scan::radial_atan2(y, x);
      const float expected = std::atan2(y, x);
      HS_EXPECT_EQ(std::signbit(actual), std::signbit(expected));
      HS_EXPECT_NEAR(actual, expected, 5e-7);
    }
  HS_EXPECT_EQ(failures, 0u);
  std::printf("  radial atan2: cases=%u max_error=%.10g x=%.8g y=%.8g\n", cases,
              maximum, worst_x, worst_y);
}

/** @brief Footprint witnesses imply independent corner winding containment. */
inline void test_radial_surface_footprint_witness() {
  ScratchScope scope(scratch_arena_a);
  Surface surface;
  const float PHASE = .231f;
  const std::array knots{Surface::Knot{0, 0, PHASE},
                         Surface::Knot{cosf(PHASE), sinf(PHASE), PHASE}};
  surface.prepare(scratch_arena_a, 7, .382f, knots);
  auto inside = [&](ReferencePoint p) {
    bool result = false;
    for (int i = 0; i < 14; ++i) {
      const auto va = surface.vertex(i), vb = surface.vertex((i + 1) % 14);
      const auto a = reference_multiply(knots[1], {va.x, va.y});
      const auto b = reference_multiply(knots[1], {vb.x, vb.y});
      if ((a.y > p.y) != (b.y > p.y) &&
          p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y) + a.x)
        result = !result;
    }
    return result;
  };
  uint32_t certificates = 0, failures = 0;
  auto check = [&](Surface::Point p, Surface::Point dx, Surface::Point dy) {
    const float theta = Scan::radial_atan2(p.y, p.x);
    if (!surface.contains_footprint_at_knot(p, dx, dy, theta, 1))
      return;
    ++certificates;
    for (int x : {-1, 1})
      for (int y : {-1, 1})
        if (!inside({p.x + .5 * (x * dx.x + y * dy.x),
                     p.y + .5 * (x * dx.y + y * dy.y)}))
          ++failures;
  };
  for (int x = -100; x <= 100; ++x)
    for (int y = -100; y <= 100; ++y) {
      const float angle = .31f * x + .17f * y;
      check({x / 100.0f, y / 100.0f},
            {.017f * cosf(angle), .017f * sinf(angle)},
            {-.011f * sinf(angle), .011f * cosf(angle)});
    }
  for (int edge = 0; edge < 14; ++edge) {
    const auto va = surface.vertex(edge), ve = surface.edge(edge);
    const auto a = reference_multiply(knots[1], {va.x, va.y});
    const auto e = reference_multiply(knots[1], {ve.x, ve.y});
    for (int i = 0; i <= 100; ++i)
      for (float epsilon : {-1e-5f, -1e-7f, 0.0f, 1e-7f, 1e-5f}) {
        const float t = i / 100.0f;
        check({float(a.x + t * e.x + epsilon * e.y),
               float(a.y + t * e.y - epsilon * e.x)},
              {1e-7f, 0}, {0, 1e-7f});
      }
  }
  hs::Pcg32 random(0x42da5819);
  auto coordinate = [&] { return rand_uniform(random, -1.0f, 1.0f); };
  for (int i = 0; i < 20000; ++i) {
    const Surface::Point p{coordinate(), coordinate()};
    const Surface::Point dx{.05f * coordinate(), .05f * coordinate()};
    const Surface::Point dy{.05f * coordinate(), .05f * coordinate()};
    check(p, dx, dy);
  }
  HS_EXPECT_GT(certificates, 1000u);
  HS_EXPECT_EQ(failures, 0u);
  HS_EXPECT_FALSE(
      surface.contains_footprint_at_knot({.2f, 0}, {.01f, 0}, {0, .01f}, 0, 0));
  std::printf("  radial footprint: certificates=%u false=%u\n", certificates,
              failures);
}

/** @brief Two-color edge AA matches the area reference within its error bound. */
inline void test_radial_surface_edge_aa() {
  ScratchScope scope(scratch_arena_a);
  using AA = Scan::RadialSurfaceEdgeAA<Surface>;
  HS_EXPECT_NEAR(AA::coverage(1, 0, 0), .5f, 1e-7f);
  HS_EXPECT_NEAR(AA::coverage(1, 1, .5f), .875f, 1e-7f);
  HS_EXPECT_NEAR(AA::coverage(1, 1, -.5f), .125f, 1e-7f);
  HS_EXPECT_NEAR(AA::coverage(1, 0, .25f), .75f, 1e-7f);
  constexpr int N = 64;
  Surface surface;
  auto *knots = scratch_arena_a.allocate_n<Surface::Knot>(N + 1);
  for (int i = 0; i <= N; ++i) {
    const float r = float(i) / N, p = sinf(3 * r + .4f);
    knots[i] = polar_knot<Surface::Knot>(r, p);
  }
  surface.prepare(scratch_arena_a, 7, .382f, {knots, N + 1});
  AA aa;
  Scan::SurfaceAreaStats stats;
  double aa_error = 0, point_error = 0;
  float worst_error = 0, worst_x = 0, worst_y = 0;
  uint32_t worse = 0;
  const auto shade = arrival_ramp(N);
  constexpr int SPAN = 20;
  constexpr int PIXELS = (2 * SPAN + 1) * (2 * SPAN + 1);
  for (int x = -SPAN; x <= SPAN; ++x)
    for (int y = -SPAN; y <= SPAN; ++y) {
      const Surface::Point p{x * .05f, y * .05f};
      const auto color =
          aa.sample(surface, p, {.05f, 0}, {0, .05f},
                    Scan::radial_atan2(p.y, p.x), 0, shade, &stats);
      HS_EXPECT_TRUE(std::isfinite(color.r));
      HS_EXPECT_GE(color.r, 0);
      HS_EXPECT_LE(color.r, 1);
      const double reference =
          area_reference(surface, p, {.05f, 0}, {0, .05f}, 12, shade);
      const auto center = surface.template sample<false, true, false>(
          p, Scan::radial_atan2(p.y, p.x));
      const double point = center.found() ? shade(center).r : 0;
      const float error = float(std::abs(color.r - reference));

      aa_error += error;
      point_error += std::abs(point - reference);
      worse += error > std::abs(point - reference) + .02;
      if (error > worst_error) {
        worst_error = error;
        worst_x = p.x;
        worst_y = p.y;
      }
    }
  HS_EXPECT_GT(stats.edge_pixels, 0u);
  HS_EXPECT_GT(stats.clips, 0u);
  HS_EXPECT_LT(worst_error, .1f);
  HS_EXPECT_LT(aa_error, point_error);
  HS_EXPECT_LT(aa_error / PIXELS, 0.005);
  HS_EXPECT_LE(worse, 10u);
  std::printf(
      "  radial edge quality: aa_mae=%.8f point_mae=%.8f worst=%.6f at=(%.4f,%.4f) worse=%u\n",
      aa_error / PIXELS, point_error / PIXELS, worst_error, worst_x, worst_y,
      worse);
  std::printf(
      "  radial edge AA: pixels=%llu edge=%llu point=%llu outside=%llu total=%llu\n",
      static_cast<unsigned long long>(stats.pixels),
      static_cast<unsigned long long>(stats.edge_pixels),
      static_cast<unsigned long long>(stats.point_intervals),
      static_cast<unsigned long long>(stats.outside_intervals),
      static_cast<unsigned long long>(stats.intervals));
  std::printf("  radial paired pixels=%llu\n",
              static_cast<unsigned long long>(stats.clips));
}

/** @brief Sampled knot segments stay within their star's radial band, with partial fold visibility. */
inline void test_radial_surface_fold_visibility() {
  ScratchScope scope(scratch_arena_a);
  constexpr int N = 64;
  Surface surface;
  surface.bind(scratch_arena_a, 7, .382f, N);
  uint32_t segments = 0, visible = 0;
  float longest = 0, max_gap = 0;
  for (int phase = 0; phase < 64; ++phase) {
    const auto knots = balanced_sine_sweep<N>(phase * math::TWO_PI_F / 64);
    surface.set_knots(knots);
    HS_EXPECT_TRUE(surface.strictly_increasing_radius());
    Scan::RadialSurfaceBoundaryCandidates::visit_candidates(
        surface, [&](const auto &candidate) {
          if (!candidate.knot)
            return;
          ++segments;
          const auto &knot = surface.knot(candidate.origin_interval);
          const float knot_radius = hypotf(knot.real, knot.imag);
          const float inner_radius = surface.inner_ratio() * knot_radius;
          constexpr float RADIAL_TOLERANCE = 1e-6f;
          bool any = false;
          for (int j = 1; j <= 5; ++j) {
            const float t = j / 6.0f;
            const Surface::Point p{
                candidate.a.x + t * (candidate.b.x - candidate.a.x),
                candidate.a.y + t * (candidate.b.y - candidate.a.y)};
            const float r = hypotf(p.x, p.y);
            HS_EXPECT_GE(r, inner_radius - RADIAL_TOLERANCE);
            HS_EXPECT_LE(r, knot_radius + RADIAL_TOLERANCE);
            const auto hit = surface.template sample<false, true, false>(
                p, Scan::radial_atan2(p.y, p.x));
            const bool is_visible =
                !hit.found() ||
                hit.interval + hit.fraction >= candidate.origin_interval - .01f;
            any |= is_visible;
            if (is_visible)
              max_gap = fmaxf(max_gap, knot_radius - r);
          }
          if (any) {
            ++visible;
            longest = fmaxf(longest, hypotf(candidate.a.x - candidate.b.x,
                                            candidate.a.y - candidate.b.y));
          }
        });
  }
  HS_EXPECT_GT(visible, 0u);
  HS_EXPECT_LT(visible, segments);
  HS_EXPECT_GT(longest, 0.0f);
  HS_EXPECT_GT(max_gap, 0.0f);
  std::printf(
      "  radial fold visibility: segments=%u visible=%u longest=%g radial_gap=%g\n",
      segments, visible, longest, max_gap);
}

/** @brief Edge shading matches the area reference at a partially covered pixel. */
inline void test_radial_surface_fixture_edge_trace() {
  ScratchScope scope(scratch_arena_a);
  const auto KNOTS = balanced_sine_sweep<64>(2.32477863f);
  Surface surface;
  surface.prepare(scratch_arena_a, 7, .382f, KNOTS);
  const Surface::Point P{-.435921282f, -.661391735f},
      DX{.0171549805f, -.00341231585f}, DY{.00249151839f, .0213687979f};
  Scan::RadialSurfaceEdgeAA<Surface> aa;
  const auto shade = arrival_ramp(64);
  const auto result = aa.sample(surface, P, DX, DY, -2.15354013f, 23, shade);
  const auto zero = aa.sample(surface, P, DX, DY, -2.15354013f, 0, shade);
  const float radius = sqrtf(P.x * P.x + P.y * P.y);
  const float extent = .5f * (sqrtf(DX.x * DX.x + DX.y * DX.y) +
                              sqrtf(DY.x * DY.x + DY.y * DY.y));
  const auto prepared =
      aa.sample(surface, P, DX, DY, -2.15354013f, 23, shade, nullptr,
                {.radius = radius, .extent = extent});
  HS_EXPECT_NEAR(prepared.r, result.r, 1e-6);
  Scan::SurfaceAreaStats disabled_stats;
  const auto uncounted = aa.template sample<false>(
      surface, P, DX, DY, -2.15354013f, 23, shade, &disabled_stats,
      {.radius = radius, .extent = extent});
  HS_EXPECT_NEAR(uncounted.r, result.r, 1e-6);
  HS_EXPECT_EQ(disabled_stats.pixels, 0u);
  const double reference = area_reference(surface, P, DX, DY, 32, shade);
  HS_EXPECT_GT(result.r, 0.0f);
  HS_EXPECT_NEAR(result.r, reference, 0.005);
  std::printf("  fixture edge trace: q=%.8f first0=%.8f reference=%.8f\n",
              result.r, zero.r, reference);
  HS_EXPECT_NEAR(result.r, zero.r, 1e-6);
}

/** @brief A pixel spanning two terminal tip edges uses both half-planes. */
inline void test_radial_surface_edge_pair_corner() {
  ScratchScope scope(scratch_arena_a);
  Surface surface;
  const std::array KNOTS{Surface::Knot{0, 0, 0}, Surface::Knot{1, 0, 0}};
  surface.prepare(scratch_arena_a, 4, .382f, KNOTS);
  Scan::RadialSurfaceEdgeAA<Surface> aa;
  Scan::SurfaceAreaStats stats;
  const auto color = aa.sample(
      surface, {.98f, 0}, {.1f, 0}, {0, .1f}, 0, 0,
      [](const Surface::Hit &) { return Scan::SurfaceColor{1, 1, 1}; }, &stats);
  const float inner = .382f * sqrtf(.5f);
  const float half_plane = .5f + .02f * inner / (.1f * (1 - inner));
  HS_EXPECT_EQ(stats.clips, 1u);
  const auto shade = [](const auto &) { return Scan::SurfaceColor{1, 1, 1}; };
  const double reference =
      area_reference(surface, {.98f, 0}, {.1f, 0}, {0, .1f}, 128, shade);
  std::printf("  terminal corner coverage %.6f area %.6f\n", color.r,
              reference);
  HS_EXPECT_NEAR(color.r, reference, .16);
  HS_EXPECT_LT(color.r, half_plane - .1f);
}

/** @brief Checks a terminal-boundary overlap against subpixel area.
 * @param knots Surface contour.
 * @param p Pixel center.
 * @param dx,dy Pixel frame.
 * @param theta Pixel azimuth.
 * @param lower_bound First candidate interval.
 * @param tolerance Maximum color error.
 * @param label Diagnostic label. */
inline void check_terminal_overlap(std::span<const Surface::Knot> knots,
                                   Surface::Point p, Surface::Point dx,
                                   Surface::Point dy, float theta,
                                   uint16_t lower_bound, double tolerance,
                                   const char *label) {
  HS_CONTEXT(label);
  ScratchScope scope(scratch_arena_a);
  Surface surface;
  surface.prepare(scratch_arena_a, 7, Plot::STAR_INNER_RATIO, knots);
  Scan::RadialSurfaceEdgeAA<Surface> aa;
  const auto shade = arrival_ramp(static_cast<int>(knots.size() - 1));
  Scan::SurfaceAreaStats stats;
  const auto result =
      aa.sample(surface, p, dx, dy, theta, lower_bound, shade, &stats);
  const double reference = area_reference(surface, p, dx, dy, 128, shade);
  HS_EXPECT_EQ(stats.clips, 1u);
  HS_EXPECT_NEAR(result.r, reference, tolerance);
  std::printf("  terminal overlap %s: aa=%g reference=%g\n", label, result.r,
              reference);
}

/** @brief Checks overlapping early and terminal boundaries against subpixel area. */
inline void test_radial_surface_terminal_background() {
  {
    const auto KNOTS = balanced_sine_sweep<24>(2.32477863f);
    const Surface::Point P{0.126707062f, -0.879523873f};
    const Surface::Point DX{0.0154463407f, -0.00674017007f};
    const Surface::Point DY{0.0113697099f, 0.0190199912f};
    check_terminal_overlap(KNOTS, P, DX, DY, -1.42771757f, 10, 0.08,
                           "folded terminal overlap");
  }
  {
    const auto KNOTS = balanced_sine_sweep<24>(2.76463132f);
    const Surface::Point P{-0.349607706f, -0.830267727f};
    const Surface::Point DX{0.0242360439f, 0.00149365724f};
    const Surface::Point DY{-0.00394339021f, 0.0215454288f};
    check_terminal_overlap(KNOTS, P, DX, DY, -1.96934056f, 10, 0.13,
                           "rotated terminal overlap");
  }
  {
    const auto KNOTS = balanced_sine_sweep<24>(1.45769410f);
    const Surface::Point P{0.851393998f, 0.705435812f};
    const Surface::Point DX{0.0215828046f, -0.0114967246f};
    const Surface::Point DY{0.0069451537f, 0.0210930854f};
    check_terminal_overlap(KNOTS, P, DX, DY, 0.691918015f, 13, 0.04,
                           "offset terminal overlap");
  }
}

/** @brief Whole-footprint occlusion takes the point path while wider pixels retain AA. */
inline void test_radial_surface_hidden_terminal() {
  ScratchScope scope(scratch_arena_a);
  const auto KNOTS = balanced_sine_sweep<24>(2.36248887f);
  Surface surface;
  surface.prepare(scratch_arena_a, 7, Plot::STAR_INNER_RATIO, KNOTS);
  Scan::RadialSurfaceEdgeAA<Surface> aa;
  for (int sector = 0; sector < 7; ++sector) {
    const float angle = sector * math::TWO_PI_F / 7;
    auto rotate = [&](Surface::Point p) {
      return Surface::Point{p.x * cosf(angle) - p.y * sinf(angle),
                            p.x * sinf(angle) + p.y * cosf(angle)};
    };
    const auto center = rotate({.220684409f, -.662453413f});
    const auto dx = rotate({.00910583977f, .0197949838f});
    const auto dy = rotate({-.021678308f, .00790116936f});
    double reference = 0;
    for (int y = 0; y < 16; ++y)
      for (int x = 0; x < 16; ++x) {
        const double u = (x + .5) / 16 - .5, v = (y + .5) / 16 - .5;
        const double hit = reference_hit(
            {center.x + u * dx.x + v * dy.x, center.y + u * dx.y + v * dy.y},
            KNOTS, 7, Plot::STAR_INNER_RATIO);
        HS_EXPECT_GT(hit, 8.0);
        HS_EXPECT_LT(hit, 10.0);
        reference += 1 - hit / 24;
      }
    reference /= 256;
    const auto shade = arrival_ramp(24, true);
    Scan::SurfaceAreaStats stats;
    int calls = 0;
    const float theta = Scan::radial_atan2(center.y, center.x);
    const auto point =
        shade(surface.sample<false, true, false>(center, theta, 7));
    const auto color = aa.sample(
        surface, center, dx, dy, theta, 7,
        [&](const Surface::Hit &hit) {
          ++calls;
          return shade(hit);
        },
        &stats);
    HS_EXPECT_EQ(stats.edge_pixels, uint64_t{0});
    HS_EXPECT_EQ(stats.outside_intervals, uint64_t{0});
    HS_EXPECT_EQ(calls, 1);
    HS_EXPECT_EQ(color.r, point.r);
    Scan::SurfaceAreaStats wide_stats;
    aa.sample(surface, center, {2 * dx.x, 2 * dx.y}, {2 * dy.x, 2 * dy.y},
              theta, 7, shade, &wide_stats);
    HS_EXPECT_EQ(wide_stats.edge_pixels, uint64_t{1});
    std::printf("  hidden terminal sector=%d aa=%g reference=%g\n", sector,
                color.r, reference);
    HS_EXPECT_NEAR(color.r, reference, .005);
  }
}

/** @brief AA colors do not fall below the footprint's first-arrival minimum. */
inline void test_radial_surface_footprint_colours() {
  ScratchScope scope(scratch_arena_a);
  const auto KNOTS = balanced_sine_sweep<24>(2.26194198f);
  Surface surface;
  surface.prepare(scratch_arena_a, 7, Plot::STAR_INNER_RATIO, KNOTS);
  Scan::RadialSurfaceEdgeAA<Surface> aa;
  const Surface::Point P{-.700527012f, -.636006296f};
  const Surface::Point DX{.00336223631f, .00599108543f};
  const Surface::Point DY{-.0201944206f, .0136090377f};
  const auto shade = arrival_ramp(24, true);
  double minimum = 1;
  for (int y = 0; y <= 64; ++y)
    for (int x = 0; x <= 64; ++x) {
      const double u = x / 64.0 - .5, v = y / 64.0 - .5;
      const double hit =
          reference_hit({P.x + u * DX.x + v * DY.x, P.y + u * DX.y + v * DY.y},
                        KNOTS, 7, Plot::STAR_INNER_RATIO);
      HS_EXPECT_GT(hit, 0.0);
      minimum = std::min(minimum, 1 - hit / 24);
    }
  Scan::SurfaceAreaStats stats;
  const auto result = aa.sample(surface, P, DX, DY,
                                Scan::radial_atan2(P.y, P.x), 0, shade, &stats);
  HS_EXPECT_EQ(stats.edge_pixels, uint64_t{1});
  HS_EXPECT_GE(result.r, minimum - .00001);
  std::printf("  footprint first-arrival range: aa=%.9f minimum=%.9f\n",
              result.r, minimum);
}

/** @brief Runs the generic point and edge-coverage oracles. */
inline void run_radial_surface_cases() {
  HS_RUN(test_radial_surface_tip_sweep);
  HS_RUN(test_radial_surface_descending_root_cancellation);
  HS_RUN(test_radial_surface_fraction_gradient);
  HS_RUN(test_radial_surface_degenerate_intervals);
  HS_RUN(test_radial_surface_block_bounds);
  HS_RUN(test_radial_surface_matches_all_edges);
  HS_RUN(test_radial_surface_atan2);
  HS_RUN(test_radial_surface_footprint_witness);
  HS_RUN(test_radial_surface_edge_aa);
  HS_RUN(test_radial_surface_fold_visibility);
  HS_RUN(test_radial_surface_fixture_edge_trace);
  HS_RUN(test_radial_surface_edge_pair_corner);
  HS_RUN(test_radial_surface_terminal_background);
  HS_RUN(test_radial_surface_hidden_terminal);
  HS_RUN(test_radial_surface_footprint_colours);
}
} // namespace hs_test::radial_surface_tests
