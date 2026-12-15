/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Property tests for SDF::Polyline, SDF::Line::from_scan_stored and 1 px stroke coverage.
 */

#include <cmath>

#include "core/animation/branch_growth.h"
#include "core/math/geometry.h"
#include "core/render/scan/raster.h"
#include "core/render/sdf/common.h"
#include "core/render/sdf/csg.h"
#include "core/render/sdf/shapes.h"
#include "tests/sdf/common.h"
#include "tests/sdf/interval_cull.h"

namespace hs_test {
namespace sdf_tests {

/** @brief 1-member Polyline of positive weight with no clips matches SDF::Line in bounds and distance. */
inline void test_polyline_single_member_matches_line() {
  constexpr int W = 96, H = 48;
  const math::Vector a = math::Vector(1.0f, 0.3f, -0.2f).normalized();
  const math::Vector b = math::Vector(0.6f, -0.4f, 0.7f).normalized();
  const float th = 0.08f;

  const SDF::Line line(a, b, th);
  SDF::PolylineMember mem{};
  mem.line = line;
  mem.weight = 1.0f;
  SDF::Polyline<16> poly;
  poly.finalize(&mem, 1u);

  const SDF::Bounds lb = line.template get_vertical_bounds<H>();
  const SDF::Bounds pb = poly.template get_vertical_bounds<H>();
  HS_EXPECT_EQ(pb.y_min, lb.y_min);
  HS_EXPECT_EQ(pb.y_max, lb.y_max);

  for (int y = 0; y < H; ++y) {
    SDF::IntervalBuffer ls, ps;
    const bool lh = line.template get_horizontal_intervals<W, H>(
        y, [&](float s, float e) { SDF::push_interval(ls, s, e); });
    const bool ph = poly.template get_horizontal_intervals<W, H>(
        y, [&](float s, float e) { SDF::push_interval(ps, s, e); });
    HS_EXPECT_EQ(ph, lh);
    HS_EXPECT_EQ(ps.size(), ls.size());
    for (size_t i = 0; i < ls.size(); ++i) {
      HS_EXPECT_EQ(ps[i].start, ls[i].start);
      HS_EXPECT_EQ(ps[i].end, ls[i].end);
    }
  }

  int covered = 0;
  for (int iy = 1; iy < 16; ++iy) {
    const float phi = (static_cast<float>(iy) / 16.0f) * math::PI_F;
    for (int ix = 0; ix < 24; ++ix) {
      const float theta = (static_cast<float>(ix) / 24.0f) * math::TWO_PI_F;
      const math::Vector p(sinf(phi) * cosf(theta), cosf(phi),
                           sinf(phi) * sinf(theta));
      SDF::DistanceResult lr{}, pr{}, fast{};
      line.distance<false>(p, lr);
      poly.distance<false>(p, pr);
      poly.distance(p, fast);
      const bool hit = lr.dist < 0.0f;
      HS_EXPECT_EQ(fast.aux, hit ? 0.0f : -1.0f);
      if (hit) {
        ++covered;
        HS_EXPECT_NEAR(pr.dist, lr.dist, 1e-6f);
        HS_EXPECT_NEAR(pr.raw_dist, lr.raw_dist, 1e-6f);
        HS_EXPECT_NEAR(pr.size, lr.size, 1e-6f);
      }
    }
  }
  HS_EXPECT_GT(covered, 0);
}

/** @brief 2-member Polyline with equal thickness/weight agrees with SDF::Union on covered probes. */
inline void test_polyline_two_members_agree_with_union() {
  const math::Vector a0 = math::Vector(1.0f, 0.2f, 0.0f).normalized();
  const math::Vector b0 = math::Vector(0.8f, 0.5f, 0.3f).normalized();
  const math::Vector a1 = b0;
  const math::Vector b1 = math::Vector(0.5f, -0.3f, 0.8f).normalized();
  const float th = 0.09f;

  const SDF::Line l0(a0, b0, th);
  const SDF::Line l1(a1, b1, th);
  const SDF::Union<SDF::Line, SDF::Line> uni(l0, l1);

  SDF::PolylineMember mems[2]{};
  mems[0].line = l0;
  mems[0].weight = 1.0f;
  mems[1].line = l1;
  mems[1].weight = 1.0f;
  SDF::Polyline<16> poly;
  poly.finalize(mems, 2u);

  int covered_checked = 0;
  for (int iy = 1; iy < 24; ++iy) {
    const float phi = (static_cast<float>(iy) / 24.0f) * math::PI_F;
    for (int ix = 0; ix < 48; ++ix) {
      const float theta = (static_cast<float>(ix) / 48.0f) * math::TWO_PI_F;
      const math::Vector p(sinf(phi) * cosf(theta), cosf(phi),
                           sinf(phi) * sinf(theta));
      SDF::DistanceResult ur{}, pr{};
      uni.distance<false>(p, ur);
      poly.distance<false>(p, pr);
      if (ur.dist < 0.0f) {
        ++covered_checked;
        HS_EXPECT_NEAR(pr.dist, ur.dist, 1e-6f);
        HS_EXPECT_NEAR(pr.raw_dist, ur.raw_dist, 1e-6f);
        HS_EXPECT_TRUE(pr.aux >= 0.0f);
      }
    }
  }
  HS_EXPECT_GT(covered_checked, 10);
}

/** @brief Polyline vertical bounds contain every positive-weight member and zero weight never wins. */
inline void test_polyline_bounds_and_zero_weight() {
  constexpr int W = 96, H = 48;
  const SDF::Line l0(math::Vector(1.0f, 0.4f, 0.0f).normalized(),
                     math::Vector(0.9f, -0.5f, 0.2f).normalized(), 0.07f);
  const SDF::Line l1(math::Vector(0.2f, 0.85f, 0.45f).normalized(),
                     math::Vector(-0.3f, 0.75f, 0.6f).normalized(), 0.07f);

  SDF::PolylineMember mems[2]{};
  mems[0].line = l0;
  mems[0].weight = 0.0f;
  mems[1].line = l1;
  mems[1].weight = 1.0f;
  SDF::Polyline<16> poly;
  poly.finalize(mems, 2u);

  // Member 0 midpoint must NOT be won by weight-0 member 0.
  SDF::DistanceResult res{};
  poly.distance(l0.mid, res);
  HS_EXPECT_TRUE(res.aux < 0.0f || res.aux >= 0.5f);

  // Now enable both and check vertical + horizontal containment.
  mems[0].weight = 0.8f;
  poly.finalize(mems, 2u);
  const SDF::Bounds pb = poly.template get_vertical_bounds<H>();
  const SDF::Bounds b0 = l0.template get_vertical_bounds<H>();
  const SDF::Bounds b1 = l1.template get_vertical_bounds<H>();
  HS_EXPECT_LE(pb.y_min, std::min(b0.y_min, b1.y_min));
  HS_EXPECT_GE(pb.y_max, std::max(b0.y_max, b1.y_max));

  for (int y = pb.y_min; y <= pb.y_max; ++y) {
    SDF::SpanBuffer<16> pspans;
    const bool ph = poly.template get_horizontal_intervals<W, H>(
        y, [&](float s, float e) { SDF::push_interval(pspans, s, e); });
    if (!ph)
      continue;
    for (int m = 0; m < 2; ++m) {
      const SDF::Bounds mb = mems[m].line.template get_vertical_bounds<H>();
      if (y < mb.y_min || y > mb.y_max)
        continue;
      SDF::IntervalBuffer ms;
      const bool mh = mems[m].line.template get_horizontal_intervals<W, H>(
          y, [&](float s, float e) { SDF::push_interval(ms, s, e); });
      HS_EXPECT_TRUE(mh);
      for (size_t i = 0; i < ms.size(); ++i) {
        bool covered = false;
        for (size_t j = 0; j < pspans.size(); ++j) {
          if (pspans[j].start <= ms[i].start + 1e-4f &&
              pspans[j].end >= ms[i].end - 1e-4f)
            covered = true;
        }
        HS_EXPECT_TRUE(covered);
      }
    }
  }
}

/** @brief Clip planes exclude beyond-plane probes and miss clearance is a valid lower bound. */
inline void test_polyline_clip_planes_and_miss_lower_bound() {
  const math::Vector a = math::Vector(1.0f, 0.0f, 0.0f);
  const math::Vector b = math::Vector(0.8f, 0.0f, 0.6f).normalized();
  const SDF::Line arc(a, b, 0.10f);
  const math::Vector clip_n = math::Vector(0.0f, 0.0f, 1.0f); // keeps z >= 0

  SDF::PolylineMember mem_inc{};
  mem_inc.line = arc;
  mem_inc.weight = 1.0f;
  mem_inc.clip_n[0] = clip_n;
  mem_inc.clip_count = 1u;
  mem_inc.clip_inclusive = 1u;
  SDF::Polyline<8> poly_inc;
  poly_inc.finalize(&mem_inc, 1u);

  SDF::PolylineMember mem_exc = mem_inc;
  mem_exc.clip_inclusive = 0u;
  SDF::Polyline<8> poly_exc;
  poly_exc.finalize(&mem_exc, 1u);

  // On the plane (p = a, z = 0): inclusive covers it, exclusive does not.
  SDF::DistanceResult r_inc{}, r_exc{};
  poly_inc.distance(a, r_inc);
  poly_exc.distance(a, r_exc);
  HS_EXPECT_TRUE(r_inc.dist < 0.0f && r_inc.aux >= 0.0f);
  HS_EXPECT_TRUE(r_exc.dist >= 0.0f && r_exc.aux < 0.0f);

  const math::Vector probe = math::Vector(1.0f, 0.1f, -0.25f).normalized();
  SDF::DistanceResult r_miss{};
  poly_inc.distance(probe, r_miss);
  HS_EXPECT_TRUE(r_miss.aux < 0.0f);
  HS_EXPECT_TRUE(r_miss.dist >= 0.0f);
  const float hemisphere_distance = asinf(-math::dot(probe, clip_n));
  HS_EXPECT_LE(r_miss.dist, hemisphere_distance +
                                static_cast<float>(math::FAST_ACOS_MAX_ERROR));
}

/** @brief Clipped polylines preserve weighted hits, group bounds and safe miss clearance. */
inline void test_polyline_multi_member_distance_and_bounds() {
  int weighted_overrides = 0;
  int bounded_groups = 0;
  int total_misses = 0;
  int cap_cull_misses = 0;
  int plane_bound_misses = 0;
  int endpoint_bound_misses = 0;
  int clip_misses = 0;

  const auto check_polyline = [&](const SDF::PolylineMember *mems,
                                  size_t count) {
    SDF::Polyline<8> poly;
    poly.finalize(mems, count);

    math::Vector axis{};
    float radius = 0.0f;
    const bool bounded = poly.bounding_cap(axis, radius);
    if (bounded) {
      constexpr int W = 96, H = 48;
      using LUT = math::TrigLUT<W, H>;
      if (!LUT::initialized)
        LUT::init();
      std::vector<uint8_t> visited;
      cull_visited<W, H>(poly.moved(axis, 0.0f), visited);
      int hits = 0;
      for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
          SDF::DistanceResult result{};
          poly.distance<false>(math::pixel_to_vector<W, H>(x, y), result);
          if (result.aux >= 0.0f) {
            ++hits;
            HS_EXPECT_TRUE(visited[y * W + x]);
          }
        }
      HS_EXPECT_GT(hits, 0);
      bounded_groups += std::count_if(mems, mems + count, [](const auto &m) {
                          return m.weight > 0.0f;
                        }) >= 2;
    }

    const auto check_probe = [&](const math::Vector &p) {
      float coverage[decltype(poly)::CAPACITY]{};
      float best_weighted = 0.0f, best_unweighted = 0.0f;
      float min_dist = SDF::FAR_SENTINEL;
      bool all_cap_culled = true;
      bool hit_plane_bound = false;
      bool hit_endpoint_bound = false;
      bool hit_clip_only = false;
      for (size_t i = 0; i < count; ++i) {
        const SDF::PolylineMember &m = mems[i];
        if (m.weight <= 0.0f)
          continue;

        if (math::dot(p, m.line.mid) >= m.line.cap.cos_radius) {
          all_cap_culled = false;
          if (math::dot(p, m.line.edge_a) >= 0.0f &&
              math::dot(p, m.line.edge_b) >= 0.0f) {
            if (fabsf(math::dot(p, m.line.n)) >= m.line.thickness)
              hit_plane_bound = true;
          } else {
            const float dot_end =
                fmaxf(math::dot(p, m.line.a), math::dot(p, m.line.b));
            if (dot_end < 1.0f - 0.5f * m.line.thickness * m.line.thickness)
              hit_endpoint_bound = true;
          }
        }

        SDF::DistanceResult lr{};
        m.line.template distance<false>(p, lr);
        float member_dist = fmaxf(0.0f, lr.dist);
        bool clipped = false;
        float clip_dist = 0.0f;
        for (uint8_t c = 0u; c < m.clip_count; ++c) {
          const float dp = math::dot(p, m.clip_n[c]);
          const bool inclusive = (m.clip_inclusive & (1u << c)) != 0;
          clipped |= inclusive ? dp < 0.0f : dp <= 0.0f;
          if (dp < 0.0f)
            clip_dist = fmaxf(clip_dist, asinf(fminf(-dp, 1.0f)));
        }
        if (!clipped) {
          coverage[i] = SDF::stroke_coverage(lr.dist, lr.size);
          best_weighted = fmaxf(best_weighted, coverage[i] * m.weight);
          best_unweighted = fmaxf(best_unweighted, coverage[i]);
        }
        if (lr.dist < 0.0f && clip_dist > 0.0f)
          hit_clip_only = true;
        member_dist = fmaxf(member_dist, clip_dist);
        if (member_dist < min_dist)
          min_dist = member_dist;
      }

      const auto check_result = [&](const SDF::DistanceResult &result,
                                    float alpha) {
        if (result.aux < 0.0f) {
          HS_EXPECT_EQ(alpha, 0.0f);
          HS_EXPECT_LE(best_weighted, 1e-5f);
          return;
        }
        HS_EXPECT_LT(result.aux, static_cast<float>(count));
        if (!(result.aux < static_cast<float>(count)))
          return;
        const auto winner = static_cast<size_t>(result.aux);
        HS_EXPECT_GT(coverage[winner] * mems[winner].weight, 0.0f);
        HS_EXPECT_NEAR(coverage[winner] * mems[winner].weight, best_weighted,
                       1e-5f);
        HS_EXPECT_NEAR(alpha, coverage[winner], 1e-5f);
        if (bounded)
          HS_EXPECT_GE(math::dot(p, axis), cosf(radius) - 1e-6f);
        if (coverage[winner] + 1e-5f < best_unweighted)
          ++weighted_overrides;
      };
      SDF::DistanceResult res{}, fast{};
      float cov = -1.0f, fast_cov = -1.0f;
      poly.distance_and_coverage<false, true>(p, res, cov);
      poly.distance_and_coverage<false, false>(p, fast, fast_cov);
      check_result(res, cov);
      check_result(fast, fast_cov);
      HS_EXPECT_EQ(res.aux, fast.aux);
      if (res.aux >= 0.0f)
        return;

      ++total_misses;
      HS_EXPECT_GE(res.dist, 0.0f);
      HS_EXPECT_LE(res.dist,
                   min_dist + static_cast<float>(math::FAST_ACOS_MAX_ERROR));
      if (all_cap_culled)
        ++cap_cull_misses;
      if (hit_plane_bound)
        ++plane_bound_misses;
      if (hit_endpoint_bound)
        ++endpoint_bound_misses;
      if (hit_clip_only)
        ++clip_misses;
    };

    for (int i = -40; i <= 40; ++i)
      check_probe(math::Vector(1.0f, 0.002f * i, 0.0f).normalized());
    check_probe(math::Vector(0.0f, 1.0f, 0.0f));
    check_probe(math::Vector(0.0f, -1.0f, 0.0f));
    for (float phi : {0.01f, 0.04f, 0.10f, math::PI_F - 0.10f,
                      math::PI_F - 0.04f, math::PI_F - 0.01f}) {
      for (int ix = 0; ix < 24; ++ix) {
        const float theta = (static_cast<float>(ix) / 24.0f) * math::TWO_PI_F;
        check_probe(math::Vector(sinf(phi) * cosf(theta), cosf(phi),
                                 sinf(phi) * sinf(theta)));
      }
    }
    for (int iy = 1; iy < 24; ++iy) {
      const float phi = (static_cast<float>(iy) / 24.0f) * math::PI_F;
      for (int ix = 0; ix < 36; ++ix) {
        const float theta = (static_cast<float>(ix) / 36.0f) * math::TWO_PI_F;
        check_probe(math::Vector(sinf(phi) * cosf(theta), cosf(phi),
                                 sinf(phi) * sinf(theta)));
      }
    }
  };

  {
    SDF::PolylineMember mems[4]{};
    mems[0].line =
        SDF::Line(math::Vector(1.0f, 0.05f, 0.0f).normalized(),
                  math::Vector(0.75f, 0.35f, 0.55f).normalized(), 0.07f);
    mems[0].weight = 1.0f;
    mems[1].line =
        SDF::Line(math::Vector(-0.6f, -0.5f, 0.6f).normalized(),
                  math::Vector(-0.2f, -0.75f, -0.6f).normalized(), 0.09f);
    mems[1].weight = 0.45f;
    mems[2].line =
        SDF::Line(math::Vector(0.3f, 0.75f, 0.55f).normalized(),
                  math::Vector(-0.25f, 0.8f, 0.52f).normalized(), 0.11f);
    mems[2].weight = 0.8f;
    mems[2].clip_n[0] = math::Vector(0.0f, 0.0f, 1.0f);
    mems[2].clip_count = 1u;
    mems[2].clip_inclusive = 1u;
    mems[3].line =
        SDF::Line(math::Vector(0.0f, 1.0f, 0.0f),
                  math::Vector(0.3f, 0.95f, 0.0f).normalized(), 0.12f);
    mems[3].weight = 0.0f;
    check_polyline(mems, 4u);
  }

  {
    SDF::PolylineMember mems[5]{};
    mems[0].line =
        SDF::Line(math::Vector(0.25f, 0.96f, 0.05f).normalized(),
                  math::Vector(-0.2f, 0.96f, 0.18f).normalized(), 0.06f);
    mems[0].weight = 0.9f;
    mems[1].line =
        SDF::Line(math::Vector(0.15f, -0.97f, -0.18f).normalized(),
                  math::Vector(-0.22f, -0.96f, 0.14f).normalized(), 0.08f);
    mems[1].weight = 0.6f;
    mems[2].line =
        SDF::Line(math::Vector(0.85f, 0.1f, -0.5f).normalized(),
                  math::Vector(0.85f, 0.1f, 0.5f).normalized(), 0.10f);
    mems[2].weight = 1.0f;
    mems[2].clip_n[0] = math::Vector(0.0f, 0.0f, 1.0f);
    mems[2].clip_count = 1u;
    mems[2].clip_inclusive = 0u;
    mems[3].line =
        SDF::Line(math::Vector(-0.85f, 0.3f, -0.4f).normalized(),
                  math::Vector(-0.55f, -0.25f, -0.78f).normalized(), 0.05f);
    mems[3].weight = 0.35f;
    mems[4].line =
        SDF::Line(math::Vector(0.1f, 0.2f, -0.97f).normalized(),
                  math::Vector(0.22f, 0.25f, -0.94f).normalized(), 0.12f);
    mems[4].weight = 0.75f;
    check_polyline(mems, 5u);
  }

  {
    SDF::PolylineMember mems[3]{};
    mems[0].line =
        SDF::Line(math::Vector(0.9f, 0.2f, 0.35f).normalized(),
                  math::Vector(0.75f, 0.5f, 0.4f).normalized(), 0.06f);
    mems[0].weight = 1.0f;
    mems[1].line =
        SDF::Line(math::Vector(0.8f, -0.2f, 0.55f).normalized(),
                  math::Vector(0.95f, -0.1f, -0.28f).normalized(), 0.08f);
    mems[1].weight = 0.5f;
    mems[2].line =
        SDF::Line(math::Vector(0.7f, 0.4f, -0.58f).normalized(),
                  math::Vector(0.85f, 0.35f, 0.38f).normalized(), 0.09f);
    mems[2].weight = 0.85f;
    mems[2].clip_n[0] = math::Vector(0.0f, 1.0f, 0.0f);
    mems[2].clip_count = 1u;
    mems[2].clip_inclusive = 1u;
    check_polyline(mems, 3u);
  }

  {
    SDF::PolylineMember mems[2]{};
    for (int i = 0; i < 2; ++i) {
      const float y = 0.04f * i;
      mems[i].line = SDF::Line(math::Vector(1, y, -0.3f).normalized(),
                               math::Vector(1, y, 0.3f).normalized(), 0.08f);
    }
    mems[0].weight = 0.25f;
    mems[1].weight = 1.0f;
    check_polyline(mems, 2u);
  }

  HS_EXPECT_GT(weighted_overrides, 0);
  HS_EXPECT_GT(bounded_groups, 0);
  HS_EXPECT_GT(total_misses, 0);
  HS_EXPECT_GT(cap_cull_misses, 0);
  HS_EXPECT_GT(plane_bound_misses, 0);
  HS_EXPECT_GT(endpoint_bound_misses, 0);
  HS_EXPECT_GT(clip_misses, 0);
}

/** @brief Prepared scan bounds retain the fresh arc's interior and distances.
 * @param fresh Reference arc.
 * @param prepared Stored or rotated scan arc. */
inline void check_scan_interior(const SDF::Line &fresh,
                                const SDF::Line &prepared) {
  constexpr int W = 144, H = 72;
  using LUT = math::TrigLUT<W, H>;
  if (!LUT::initialized)
    LUT::init();
  std::vector<uint8_t> visited;
  cull_visited<W, H>(prepared, visited);
  int interior = 0;
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      const float sp = LUT::sin_phi[y];
      const math::Vector p(sp * LUT::cos_theta_data()[x], LUT::cos_phi[y],
                           sp * LUT::sin_theta[x]);
      const float dist = SDF::distance_of(fresh, p).dist;
      if (dist < 0) {
        ++interior;
        HS_EXPECT_TRUE(visited[y * W + x]);
        HS_EXPECT_NEAR(SDF::distance_of(prepared, p).dist, dist, 1e-6f);
      }
    }
  HS_EXPECT_GT(interior, 0);
}

/** @brief Rotated scan bounds retain every interior pixel of a fresh arc. */
inline void test_from_scan_rotated_retains_interior() {
  constexpr float TH = 0.05f;
  constexpr float PAD = TH + 3.0f * SDF::ANNULAR_ANGLE_PAD +
                        SDF::SCAN_AZIMUTH_QUANTUM +
                        static_cast<float>(math::FAST_ATAN2_MAX_ERROR);
  const auto check = [&](const math::Vector &a, const math::Vector &b) {
    const SDF::Line fresh(a, b, TH);
    const auto rotated = SDF::Line::from_scan_rotated(
        a, b, TH, cosf(PAD), sinf(PAD), math::angle_between(a, b));
    check_scan_interior(fresh, rotated);
  };
  for (int i = 0; i < 24; ++i) {
    const auto mid = math::fib_spiral(24, 0.5f, i);
    const auto tangent = math::cross(mid, math::X_AXIS).normalized();
    const float half_arc = 0.04f + 0.0069f * i;
    check(mid * cosf(half_arc) - tangent * sinf(half_arc),
          mid * cosf(half_arc) + tangent * sinf(half_arc));
  }
  for (int pole : {-1, 1})
    for (float tilt : {0.0f, 0.1f, 0.45f}) {
      const math::Vector mid(sinf(tilt), pole * cosf(tilt), 0.0f);
      const math::Vector side(0, 0, sinf(0.19f));
      check(mid * cosf(0.19f) - side, mid * cosf(0.19f) + side);
    }
}

/** @brief Line::from_scan_stored matches fresh Line distance and bounds within stored quantization bounds. */
inline void test_from_scan_stored_matches_fresh_line_bounds() {
  constexpr int SAMPLES = 24;
  constexpr float LAT_QUANTUM = Animation::detail::LAT_QUANTUM;
  constexpr float AZ_QUANTUM = SDF::SCAN_AZIMUTH_QUANTUM;
  const float th = 0.05f;
  const uint8_t arc_code = Animation::detail::choose_arc_unit_code(0.40f);
  const float arc_unit = Animation::detail::decode_arc_unit(arc_code);
  const float pad = th + 3.0f * SDF::ANNULAR_ANGLE_PAD + AZ_QUANTUM +
                    static_cast<float>(math::FAST_ATAN2_MAX_ERROR);
  const float cos_pad = cosf(pad);
  const float sin_pad = sinf(pad);

  auto check_arc = [&](const math::Vector &a, const math::Vector &b, int pole) {
    const float arc = math::angle_between(a, b);
    const float lat_a = Animation::detail::decode_lat_i16(
        Animation::detail::encode_lat_i16(asinf(a.y)));
    const float lat_b = Animation::detail::decode_lat_i16(
        Animation::detail::encode_lat_i16(asinf(b.y)));
    const math::Vector mid = (a + b).normalized();
    float lat_min = std::min(lat_a, lat_b), lat_max = std::max(lat_a, lat_b);
    const auto fields =
        Animation::detail::scan_member_fields(a, b, lat_min, lat_max);
    Animation::BranchScanNode node{};
    Animation::detail::store_scan_member_fields(node, fields, arc, arc_unit);
    const float cap_az = Animation::detail::decode_az_i16(node.cap_az_i16);
    const float stored_arc = static_cast<float>(node.arc_units) * arc_unit;
    const bool turned = node.turn_flag != 0;

    const SDF::Line fresh(a, b, th);
    const SDF::Line restored =
        SDF::Line::from_scan_stored(a, b, th, cos_pad, sin_pad, lat_a, lat_b,
                                    LAT_QUANTUM, cap_az, stored_arc, turned);

    check_scan_interior(fresh, restored);
    if (pole != 0) {
      HS_EXPECT_TRUE(turned);
      const float phi = pole > 0 ? 0.0f : math::PI_F;
      HS_EXPECT_LE(restored.cap.phi_min, phi);
      HS_EXPECT_GE(restored.cap.phi_max, phi);
    }
    HS_EXPECT_LE(restored.cap.phi_min, fresh.cap.phi_min + 1e-6f);
    HS_EXPECT_GE(restored.cap.phi_max, fresh.cap.phi_max - 1e-6f);
    HS_EXPECT_GE(restored.cap.radius, fresh.cap.radius - 1e-6f);
    HS_EXPECT_LE(restored.cap.cos_radius, fresh.cap.cos_radius + 1e-6f);
    HS_EXPECT_NEAR(restored.cap.cos_radius * restored.cap.cos_radius +
                       restored.cap.sin_radius * restored.cap.sin_radius,
                   1.0f, 1e-5f);
    const float phi_tol =
        (turned ? 0.5f * stored_arc : 0.0f) + 2.0f * LAT_QUANTUM + 1e-5f;
    HS_EXPECT_GE(restored.cap.phi_min, fresh.cap.phi_min - phi_tol);
    HS_EXPECT_LE(restored.cap.phi_max, fresh.cap.phi_max + phi_tol);
    HS_EXPECT_LE(restored.cap.radius,
                 fresh.cap.radius + 0.5f * arc_unit + AZ_QUANTUM + 1e-5f);

    SDF::DistanceResult rf{}, rr{};
    fresh.distance(mid, rf);
    restored.distance(mid, rr);
    HS_EXPECT_NEAR(rr.dist, rf.dist, 1e-6f);
  };

  for (int i = 0; i < SAMPLES; ++i) {
    const float t = static_cast<float>(i) * 0.43f;
    const math::Vector a =
        math::Vector(cosf(t), 0.72f * sinf(t * 1.7f), sinf(t)).normalized();
    const math::Vector delta =
        math::Vector(-sinf(t) * 0.15f, 0.08f * cosf(t * 2.1f), cosf(t) * 0.15f);
    const math::Vector b = (a + delta).normalized();
    check_arc(a, b, 0);
  }
  for (int pole : {-1, 1}) {
    const float y = pole * cosf(0.12f);
    check_arc(math::Vector(sinf(0.12f), y, 0.0f),
              math::Vector(-sinf(0.12f), y, 0.0f), pole);
  }
}

/** @brief 1 px flat-profile horizontal stroke keeps constant row-summed coverage across fractional shifts. */
inline void test_flat_one_pixel_row_sum_invariance() {
  constexpr int H = 144;
  constexpr float PIXEL_RAD = math::PI_F / static_cast<float>(H);
  const math::LatitudeGeometry geometry(H);
  for (int step = 0; step < 10; ++step) {
    const float shift = (static_cast<float>(step) / 10.0f) * PIXEL_RAD;
    const float y_center = 0.5f * math::PI_F + shift;
    float sum = 0.0f;
    for (int row = H / 2 - 3; row <= H / 2 + 3; ++row) {
      const float phi = geometry.row_to_phi(row);
      const float raw_d = fabsf(phi - y_center);
      const float signed_d = raw_d - PIXEL_RAD;
      sum += SDF::stroke_coverage(signed_d, PIXEL_RAD);
    }
    HS_EXPECT_NEAR(sum, PIXEL_RAD / geometry.radians_per_row(), 0.05f);
  }
}

} // namespace sdf_tests
} // namespace hs_test
