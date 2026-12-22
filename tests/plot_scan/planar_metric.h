/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Azimuthal projection and planar arc-length metric tests.
 */

#include "tests/plot_scan/fixture.h"
#include "tests/plot_scan/sampling_fixture.h"

namespace hs_test {
namespace plot_scan_tests {

// ============================================================================
// Azimuthal-equidistant projection and dual-metric planar arc length.
// ============================================================================

/**
 * @brief Great-circle angle between two unit vectors, accurate for tiny angles.
 */
inline float az_arc_exact(const math::Vector &p, const math::Vector &q) {
  return static_cast<float>(hs_test::chord_angle_between(p, q));
}

/**
 * @brief azimuthal_project's radius equals the great-circle angle from center.
 */
inline void test_azimuthal_project_radius_is_geodesic_angle() {
  hs::random().seed(0xA21E);
  int mid = 0;
  for (int trial = 0; trial < 4000; ++trial) {
    math::Basis basis = math::make_basis(math::Quaternion(), rand_unit());
    math::Vector p = rand_unit();
    float geo = az_arc_exact(p, basis.v);
    auto proj = Plot::azimuthal_project(p, basis);
    float r = std::hypot(proj.x, proj.y);
    HS_EXPECT_NEAR(r, geo, 5e-3f * (geo + 1.0f));
    if (geo > 0.3f && geo < math::PI_F - 0.3f)
      ++mid;
  }
  HS_EXPECT_GT(mid, 1000);
}

/** Relative allowance on a plane->sphere->plane roundtrip, scaled by R + 1. */
constexpr float AZ_ROUNDTRIP_REL_TOL = 2e-2f;

/**
 * @brief azimuthal_project and azimuthal_unproject invert each other.
 * @details plane->sphere->plane and sphere->plane->sphere both return the
 *          input, away from the antipodal band where the azimuth is unstable.
 */
inline void test_azimuthal_roundtrip_identity() {
  hs::random().seed(0xB33F);
  int fwd = 0;
  for (int trial = 0; trial < 4000; ++trial) {
    math::Basis basis = math::make_basis(math::Quaternion(), rand_unit());

    float r = hs::rand_f(0.05f, math::PI_F - 0.05f);
    float th = hs::rand_f(-math::PI_F, math::PI_F);
    float Px = r * std::cos(th), Py = r * std::sin(th);
    math::Vector s = Plot::azimuthal_unproject(Px, Py, basis);
    auto rp = Plot::azimuthal_project(s, basis);
    HS_EXPECT_NEAR(rp.x, Px, AZ_ROUNDTRIP_REL_TOL * (r + 1.0f));
    HS_EXPECT_NEAR(rp.y, Py, AZ_ROUNDTRIP_REL_TOL * (r + 1.0f));

    math::Vector p = rand_unit();
    if (Plot::at_planar_antipode(p, basis))
      continue;
    auto proj = Plot::azimuthal_project(p, basis);
    math::Vector back = Plot::azimuthal_unproject(proj.x, proj.y, basis);
    HS_EXPECT_NEAR(math::angle_between(p, back), 0.0f, 1.5e-2f);
    ++fwd;
  }
  HS_EXPECT_GT(fwd, 3000);
}

/**
 * @brief azimuthal_unproject lands on the great-circle point at (R, theta).
 */
inline void test_azimuthal_unproject_hits_great_circle_point() {
  hs::random().seed(0xC0DE);
  int n = 0;
  for (int trial = 0; trial < 4000; ++trial) {
    math::Basis basis = math::make_basis(math::Quaternion(), rand_unit());
    float r = hs::rand_f(0.02f, math::PI_F - 0.02f);
    float th = hs::rand_f(-math::PI_F, math::PI_F);
    math::Vector got =
        Plot::azimuthal_unproject(r * std::cos(th), r * std::sin(th), basis);
    math::Vector want = disk_point(basis, r, th);
    HS_EXPECT_NEAR(math::angle_between(got, want), 0.0f, 1e-2f);
    float got_R = math::angle_between(got, basis.v);
    if (got_R > 0.05f && got_R < math::PI_F - 0.05f)
      ++n;
  }
  HS_EXPECT_GT(n, 3900);
}

/** @brief Short radial edges retain their length through both arc tables. */
inline void test_planar_arc_length_preserves_short_chords() {
  const math::Basis basis = oblique_ring_basis();
  for (int i = 1; i <= 10; ++i) {
    const float radius = i * 5e-5f;
    for (float azimuth : {0.0f, 0.5f, 1.0f, 1.5f}) {
      const auto a = disk_point(basis, radius, azimuth);
      const auto b = disk_point(basis, radius, azimuth + math::PI_F);
      const float exact = az_arc_exact(a, b);
      const auto span = Plot::make_planar_edge_span(a, b, basis);
      const auto end = Plot::azimuthal_unproject(span.p1.x + span.dx,
                                                 span.p1.y + span.dy, basis);
      const auto sampler = Plot::make_planar_edge_sampler(span, end, basis);
      HS_EXPECT_NEAR(Plot::planar_arc_length(a, b, basis), exact,
                     0.03f * exact);
      HS_EXPECT_NEAR(sampler.dist, exact, 0.03f * exact);
    }
  }
}

/**
 * @brief planar_arc_length matches a fine libm quadrature of the edge.
 * @details Enough edges must bow past their great-circle chord to separate
 *          the planar metric from the geodesic one.
 */
inline void test_planar_arc_length_matches_fine_quadrature() {
  hs::random().seed(0xD41A);
  int bows = 0;
  float max_rel_err = 0.0f;
  for (int trial = 0; trial < 3000; ++trial) {
    math::Basis basis = math::make_basis(math::Quaternion(), rand_unit());
    float r1 = hs::rand_f(0.2f, 1.2f), r2 = hs::rand_f(0.2f, 1.2f);
    float t1 = hs::rand_f(-math::PI_F, math::PI_F),
          t2 = t1 + hs::rand_f(0.15f, 0.8f);
    math::Vector a =
        Plot::azimuthal_unproject(r1 * std::cos(t1), r1 * std::sin(t1), basis);
    math::Vector b =
        Plot::azimuthal_unproject(r2 * std::cos(t2), r2 * std::sin(t2), basis);
    if (Plot::at_planar_antipode(a, basis) ||
        Plot::at_planar_antipode(b, basis))
      continue;

    auto p1 = Plot::azimuthal_project(a, basis);
    auto p2 = Plot::azimuthal_project(b, basis);
    constexpr int N = 2000;
    float fine = 0.0f;
    const auto point = [&](float x, float y) {
      return disk_point(basis, std::hypot(x, y), std::atan2(y, x));
    };
    math::Vector prev = point(p1.x, p1.y);
    for (int i = 1; i <= N; ++i) {
      float t = static_cast<float>(i) / N;
      math::Vector cur =
          point(p1.x + (p2.x - p1.x) * t, p1.y + (p2.y - p1.y) * t);
      fine += az_arc_exact(prev, cur);
      prev = cur;
    }
    float got = Plot::planar_arc_length(a, b, basis);
    float geo = az_arc_exact(a, b);

    HS_EXPECT_NEAR(got, fine, 0.05f * fine + 5e-3f);
    if (fine > geo * 1.005f)
      ++bows;
    max_rel_err = std::max(max_rel_err, std::abs(got - fine) / (fine + 1e-4f));
  }
  HS_EXPECT_GT(bows, 500);
  HS_EXPECT_LT(max_rel_err, 0.1f);
}

/**
 * @brief The dual metric: radial edges are isometric, azimuthal edges bow.
 * @details A constant-azimuth edge is a meridian great circle, so its planar
 *          arc length equals the geodesic angle exactly; a constant-radius edge
 *          bows strictly past its chord, and the bow grows with radius as the
 *          azimuthal stretch R/sin R rises.
 */
inline void test_dual_metric_radial_vs_azimuthal() {
  hs::random().seed(0xE1A5);
  for (int trial = 0; trial < 2000; ++trial) {
    math::Basis basis = math::make_basis(math::Quaternion(), rand_unit());

    float th = hs::rand_f(-math::PI_F, math::PI_F);
    float Ra = hs::rand_f(0.1f, 0.6f), Rb = hs::rand_f(0.8f, 1.4f);
    math::Vector a =
        Plot::azimuthal_unproject(Ra * std::cos(th), Ra * std::sin(th), basis);
    math::Vector b =
        Plot::azimuthal_unproject(Rb * std::cos(th), Rb * std::sin(th), basis);
    HS_EXPECT_NEAR(Plot::planar_arc_length(a, b, basis),
                   math::angle_between(a, b), 1.2e-2f);

    float a1 = hs::rand_f(-math::PI_F, math::PI_F), a2 = a1 + 2.4f;
    auto bow = [&](float rad) {
      math::Vector p = Plot::azimuthal_unproject(rad * std::cos(a1),
                                                 rad * std::sin(a1), basis);
      math::Vector q = Plot::azimuthal_unproject(rad * std::cos(a2),
                                                 rad * std::sin(a2), basis);
      const float chord = math::angle_between(p, q);
      return Plot::planar_arc_length(p, q, basis) - chord;
    };
    float lo = bow(1.0f), hi = bow(1.3f);
    HS_EXPECT_GT(lo, 1.5e-2f);
    HS_EXPECT_GT(hi, lo);
  }
}

/**
 * @brief planar_arc_cumul is monotone and totals what the rasterizer walks.
 * @details Bounded below by the geodesic angle.
 */
inline void test_planar_arc_cumul_monotone_and_endpoints() {
  hs::random().seed(0xF00D);
  int checked = 0;
  for (int trial = 0; trial < 2000; ++trial) {
    math::Basis basis = math::make_basis(math::Quaternion(), rand_unit());
    float r1 = hs::rand_f(0.1f, 1.3f), r2 = hs::rand_f(0.1f, 1.3f);
    float t1 = hs::rand_f(-math::PI_F, math::PI_F),
          t2 = t1 + hs::rand_f(0.3f, 1.5f);
    math::Vector a =
        Plot::azimuthal_unproject(r1 * std::cos(t1), r1 * std::sin(t1), basis);
    math::Vector b =
        Plot::azimuthal_unproject(r2 * std::cos(t2), r2 * std::sin(t2), basis);
    if (Plot::at_planar_antipode(a, basis) ||
        Plot::at_planar_antipode(b, basis))
      continue;

    auto p1 = Plot::azimuthal_project(a, basis);
    auto p2 = Plot::azimuthal_project(b, basis);
    std::array<float, Plot::PLANAR_LEN_SAMPLES + 1> cumul;
    Plot::planar_arc_cumul(p1, p2.x - p1.x, p2.y - p1.y, basis, cumul);

    HS_EXPECT_NEAR(cumul[0], 0.0f, 1e-6f);
    for (int k = 1; k <= Plot::PLANAR_LEN_SAMPLES; ++k)
      HS_EXPECT_GT(cumul[k], cumul[k - 1]);
    // Table, edge sampler and planar_arc_length total the same length.
    const Plot::PlanarEdgeSpan span = Plot::make_planar_edge_span(a, b, basis);
    const math::Vector span_end = Plot::azimuthal_unproject(
        span.p1.x + span.dx, span.p1.y + span.dy, basis);
    const Plot::PlanarEdgeSampler sampler =
        Plot::make_planar_edge_sampler(span, span_end, basis);
    constexpr float TOTAL_TOL = 2e-5f;
    HS_EXPECT_NEAR(cumul[Plot::PLANAR_LEN_SAMPLES], sampler.dist, TOTAL_TOL);
    HS_EXPECT_NEAR(Plot::planar_arc_length(a, b, basis), sampler.dist,
                   TOTAL_TOL);
    // Triangle inequality against the endpoints the table joins.
    const math::Vector chart_start =
        Plot::azimuthal_unproject(p1.x, p1.y, basis);
    const float endpoint_cos = math::dot(chart_start, span_end) /
                               sqrtf(math::dot(chart_start, chart_start) *
                                     math::dot(span_end, span_end));
    constexpr float CHORD_ERROR_BUDGET =
        Plot::PLANAR_LEN_SAMPLES * math::FAST_ACOS_PEAK_ERROR;
    HS_EXPECT_GE(cumul[Plot::PLANAR_LEN_SAMPLES],
                 acosf(hs::clamp(endpoint_cos, -1.0f, 1.0f)) -
                     CHORD_ERROR_BUDGET);
    ++checked;
  }
  HS_EXPECT_GT(checked, 1500);
}

} // namespace plot_scan_tests
} // namespace hs_test
