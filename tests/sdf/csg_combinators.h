/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "tests/sdf/common.h"

namespace hs_test::sdf_tests {

// ============================================================================
// Union — min of distances
// ============================================================================

/** @brief Verifies Union returns the min of member distances, picking the closest shape. */
inline void test_union_picks_closest_shape() {
  SDF::Line la(math::Vector(1, 0, 0), math::Vector(0, 0, 1), 0.1f);
  SDF::Line lb(math::Vector(-1, 0, 0), math::Vector(0, 0, -1), 0.2f);

  SDF::Union<SDF::Line, SDF::Line> u(la, lb);

  math::Vector mid_a =
      ((math::Vector(1, 0, 0) + math::Vector(0, 0, 1)) * 0.5f).normalized();
  auto r = SDF::distance_of(u, mid_a);
  HS_EXPECT_NEAR(r.dist, -0.1f, 5e-4f);
  HS_EXPECT_NEAR(r.size, 0.1f, 1e-6f);
  HS_EXPECT_NEAR(r.raw_dist, SDF::distance_of(la, mid_a).raw_dist, 1e-6f);

  math::Vector mid_b =
      ((math::Vector(-1, 0, 0) + math::Vector(0, 0, -1)) * 0.5f).normalized();
  auto r2 = SDF::distance_of(u, mid_b);
  HS_EXPECT_NEAR(r2.dist, -0.2f, 5e-4f);
  HS_EXPECT_NEAR(r2.size, 0.2f, 1e-6f);
  HS_EXPECT_NEAR(r2.raw_dist, SDF::distance_of(lb, mid_b).raw_dist, 1e-6f);
}

// ============================================================================
// Subtract — max(A, -B)
// ============================================================================

/** @brief Verifies a point inside A but outside B stays inside the difference A - B. */
inline void test_subtract_inside_a_outside_b_remains_inside() {
  SDF::Line la(math::Vector(1, 0, 0), math::Vector(0, 0, 1), 0.2f);
  SDF::Line lb(math::Vector(-1, 0, 0), math::Vector(0, 0, -1), 0.1f);
  SDF::Subtract<SDF::Line, SDF::Line> s(la, lb);

  math::Vector mid_a =
      ((math::Vector(1, 0, 0) + math::Vector(0, 0, 1)) * 0.5f).normalized();
  auto r = SDF::distance_of(s, mid_a);
  HS_EXPECT_TRUE(r.dist < 0.0f);
}

/** @brief Verifies a point inside both A and B becomes outside the difference A - B. */
inline void test_subtract_inside_both_becomes_outside() {
  // Same line for A and B → A - A is empty everywhere.
  SDF::Line la(math::Vector(1, 0, 0), math::Vector(0, 0, 1), 0.1f);
  SDF::Subtract<SDF::Line, SDF::Line> s(la, la);
  math::Vector mid =
      ((math::Vector(1, 0, 0) + math::Vector(0, 0, 1)) * 0.5f).normalized();
  auto r = SDF::distance_of(s, mid);
  // max(dist(A), -dist(B)) = max(-0.1, 0.1) = 0.1 → outside.
  HS_EXPECT_NEAR(r.dist, 0.1f, 1e-3f);
}

/** @brief Verifies the AA size metric stays the minuend's when the subtrahend wins. */
inline void test_subtract_keeps_minuend_size_when_b_wins() {
  math::Vector p(1, 0, 0), q(0, 0, 1);
  SDF::Line la(p, q, 0.1f);
  SDF::Line lb(p, q, 0.4f);
  SDF::Subtract<SDF::Line, SDF::Line> s(la, lb);
  auto r = SDF::distance_of(s, ((p + q) * 0.5f).normalized());
  HS_EXPECT_NEAR(r.dist, 0.4f, 1e-3f);
  HS_EXPECT_NEAR(r.size, 0.1f, 1e-6f);
}

namespace sdf_interval_detail {
/**
 * @brief Mock SDF shape that emits a fixed (possibly unsorted, multi-) interval list.
 */
struct MockIntervalShape {
  static constexpr bool BLENDS_SMOOTHLY = true; ///< Enables smooth CSG bounds.
  const std::vector<std::pair<float, float>>
      *ivs; /**< Interval list this mock replays. */
  static constexpr bool is_solid =
      true; /**< Marks the mock as a solid fill shape. */
  /**
   * @brief Emits the stored intervals to the scanline sink.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam Out Interval-sink callable type taking (start, end).
   * @param out Sink invoked once per stored interval.
   * @return Always true: this mock definitively produces intervals.
   */
  template <int W, int H, typename Out>
  bool get_horizontal_intervals(int, Out out) const {
    for (const auto &p : *ivs)
      out(p.first, p.second);
    return true;
  }
  /**
   * @brief Claims every row, matching the unconditional interval emission.
   * @tparam H Canvas height in rows.
   * @return Row bounds spanning the canvas.
   */
  template <int H> SDF::Bounds get_vertical_bounds() const {
    return {0, H - 1};
  }
};

/**
 * @brief Mock that falls back to a full-row scan.
 * @details Returning false means "I cannot produce intervals — caller must scan
 *   the whole row with distance()", NOT that the shape covers the row.
 */
struct MockFullWidthShape {
  static constexpr bool BLENDS_SMOOTHLY = true;
  /** @brief Claims all rows for full-scan fallback. */
  template <int H> SDF::Bounds get_vertical_bounds() const {
    return {0, H - 1};
  }
  static constexpr bool is_solid =
      true; /**< Marks the mock as a solid fill shape. */
  /**
   * @brief Declines to emit intervals, forcing a full-row distance scan.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam Out Interval-sink callable type (unused).
   * @return Always false: caller must scan the whole row with distance().
   */
  template <int W, int H, typename Out>
  bool get_horizontal_intervals(int, Out) const {
    return false;
  }
};

/**
 * @brief Mock that violates the interval protocol by emitting before falling back.
 * @details The protocol requires a false return to emit nothing.
 */
struct MockEmitThenFullWidthShape {
  static constexpr bool BLENDS_SMOOTHLY = true;
  /** @brief Claims all rows for full-scan fallback. */
  template <int H> SDF::Bounds get_vertical_bounds() const {
    return {0, H - 1};
  }
  static constexpr bool is_solid =
      true; /**< Marks the mock as a solid fill shape. */
  /**
   * @brief Emits one span and then requests a full-row distance scan anyway.
   * @tparam W Canvas width in pixels.
   * @tparam H Canvas height in pixels.
   * @tparam Out Interval-sink callable type taking (start, end).
   * @param out Sink invoked once before the fallback.
   * @return Always false.
   */
  template <int W, int H, typename Out>
  bool get_horizontal_intervals(int, Out out) const {
    out(10.0f, 30.0f);
    return false;
  }
};
/** @brief Checks a row's spans as a set, in any emission order, under a
 *  caller label. */
template <int W, int H, typename Shape>
inline void expect_spans(const char *label, const Shape &shape, int row,
                         std::span<const std::pair<float, float>> expected,
                         float tolerance) {
  HS_CONTEXT(label);
  std::vector<std::pair<float, float>> actual;
  const bool handled = shape.template get_horizontal_intervals<W, H>(
      row, [&](float start, float end) { actual.emplace_back(start, end); });
  HS_EXPECT_TRUE(handled);
  HS_EXPECT_SIZE_OR_RETURN(actual, expected.size());
  std::vector<std::pair<float, float>> wanted(expected.begin(), expected.end());
  std::sort(actual.begin(), actual.end());
  std::sort(wanted.begin(), wanted.end());
  for (size_t i = 0; i < actual.size(); ++i) {
    HS_CONTEXT("span", i);
    HS_EXPECT_NEAR(actual[i].first, wanted[i].first, tolerance);
    HS_EXPECT_NEAR(actual[i].second, wanted[i].second, tolerance);
  }
}

} // namespace sdf_interval_detail

/**
 * @brief Verifies a solid B's spans never carve the minuend's scanline emission.
 * @details A child's spans bound its coverage, so every subtrahend is carved
 *   per pixel by max(A, -B), leaving A's spans intact whatever B emits.
 */
inline void test_subtract_solid_b_leaves_the_minuend_uncarved() {
  using P = std::pair<float, float>;
  using Mock = sdf_interval_detail::MockIntervalShape;
  std::vector<P> a_ivs = {{0.0f, 40.0f}, {60.0f, 100.0f}};
  std::vector<P> b_ivs = {{60.0f, 70.0f}, {20.0f, 30.0f}}; // unsorted, multi
  Mock a{&a_ivs}, b{&b_ivs};
  SDF::Subtract<Mock, Mock> s(a, b);

  const std::pair<float, float> EXPECTED[] = {{0.0f, 40.0f}, {60.0f, 100.0f}};
  sdf_interval_detail::expect_spans<256, 128>("solid B leaves minuend", s, 0,
                                              EXPECTED, 1e-4f);
}

/**
 * @brief Verifies a star notch inside the subtrahend's bounding cap still gets scanned.
 * @details Star emits its circumscribed disc as one span.
 */
inline void test_subtract_star_notch_columns_survive_the_carve() {
  using P = std::pair<float, float>;
  constexpr int W = 256, H = 128;
  // Axis +Z puts the shared center at column W/4, clear of the theta=0 seam.
  const math::Basis B{math::Vector(1, 0, 0), math::Vector(0, 0, 1),
                      math::Vector(0, 1, 0)};
  constexpr float OUTER = 0.5f; // star tip radius (radians)
  SDF::PlanarPolygon poly(B, 0.7f / (math::PI_F / 2.0f), 5,
                          0.0f); // apothem 0.566 > outer
  SDF::Star star(B, OUTER / (math::PI_F / 2.0f), 5, 0.0f);
  SDF::Subtract<SDF::PlanarPolygon, SDF::Star> s(poly, star);

  // Half a sector off a tip, just short of the tip radius: a notch.
  const float POLAR = 0.9f * OUTER, AZ = math::PI_F / 5.0f;
  math::Vector p = (B.v * std::cos(POLAR) +
                    (B.u * std::cos(AZ) + B.w * std::sin(AZ)) * std::sin(POLAR))
                       .normalized();
  HS_EXPECT_TRUE(SDF::distance_of(star, p).dist > 0.0f);
  HS_EXPECT_TRUE(SDF::distance_of(poly, p).dist < 0.0f);
  HS_EXPECT_TRUE(SDF::distance_of(s, p).dist < 0.0f);

  float phi = std::acos(hs::clamp(p.y, -1.0f, 1.0f));
  int y = static_cast<int>(math::phi_to_y<H>(phi) + 0.5f);
  float theta = std::atan2(p.z, p.x);
  if (theta < 0.0f)
    theta += math::TWO_PI_F;
  const float col = theta * W / math::TWO_PI_F;

  std::vector<P> out;
  bool ok = s.get_horizontal_intervals<W, H>(
      y, [&](float st, float en) { out.push_back({st, en}); });
  HS_EXPECT_TRUE(ok);
  bool covered = false;
  for (const auto &iv : out)
    covered = covered || (col >= iv.first && col <= iv.second);
  HS_EXPECT_TRUE(covered);
}

/**
 * @brief Verifies Subtract emits every A interval, including with empty B.
 * @details Subtract never consults B's intervals. No A span is dropped or
 *   merged.
 */
inline void test_subtract_empty_b_emits_every_a_span() {
  using P = std::pair<float, float>;
  using Mock = sdf_interval_detail::MockIntervalShape;
  std::vector<P> a_ivs = {{50.0f, 60.0f}, {0.0f, 10.0f}}; // unsorted
  std::vector<P> b_ivs = {};
  Mock a{&a_ivs}, b{&b_ivs};
  SDF::Subtract<Mock, Mock> s(a, b);

  const std::pair<float, float> EXPECTED[] = {{50.0f, 60.0f}, {0.0f, 10.0f}};
  sdf_interval_detail::expect_spans<256, 128>("empty B", s, 0, EXPECTED, 1e-4f);
}

/**
 * @brief Verifies a subtrahend that cannot produce intervals costs the minuend nothing.
 * @details B's fallback neither widens the row to a full scan nor erases A.
 */
inline void test_subtract_full_width_b_still_emits_the_minuend() {
  using P = std::pair<float, float>;
  using MockA = sdf_interval_detail::MockIntervalShape;
  using MockB = sdf_interval_detail::MockFullWidthShape;
  std::vector<P> a_ivs = {{0.0f, 100.0f}};
  MockA a{&a_ivs};
  MockB b;
  SDF::Subtract<MockA, MockB> s(a, b);

  const std::pair<float, float> EXPECTED[] = {{0.0f, 100.0f}};
  sdf_interval_detail::expect_spans<256, 128>("full-width B", s, 0, EXPECTED,
                                              1e-4f);
}

/** @brief Verifies Subtract forwards an unwrapped minuend band. */
inline void test_subtract_seam_straddle_forwards_minuend() {
  using P = std::pair<float, float>;
  using Mock = sdf_interval_detail::MockIntervalShape;
  std::vector<P> a_ivs = {{-10.0f, 10.0f}};  // seam band, negative frame
  std::vector<P> b_ivs = {{246.0f, 266.0f}}; // same band, [W,2W) frame (W=256)
  Mock a{&a_ivs}, b{&b_ivs};
  SDF::Subtract<Mock, Mock> s(a, b);

  const std::pair<float, float> EXPECTED[] = {{-10.0f, 10.0f}};
  sdf_interval_detail::expect_spans<256, 128>("seam straddle minuend", s, 0,
                                              EXPECTED, 1e-4f);
}

/** @brief Verifies Subtract preserves all minuend spans. */
inline void test_subtract_many_arc_preserves_minuend() {
  using P = std::pair<float, float>;
  using Mock = sdf_interval_detail::MockIntervalShape;
  std::vector<P> a_ivs = {{-6.0f, 4.0f},    {250.0f, 262.0f}, // seam straddlers
                          {20.0f, 30.0f},   {40.0f, 50.0f},   {60.0f, 70.0f},
                          {80.0f, 90.0f},   {100.0f, 110.0f}, {120.0f, 130.0f},
                          {140.0f, 150.0f}, {160.0f, 170.0f}, {180.0f, 190.0f},
                          {200.0f, 210.0f}};
  while (a_ivs.size() < SDF::INTERVAL_SPAN_CAP) {
    const float start = static_cast<float>(a_ivs.size()) * 0.25f;
    a_ivs.push_back({start, start + 0.125f});
  }
  std::vector<P> b_ivs = {{45.0f, 55.0f}, {125.0f, 135.0f}};
  Mock a{&a_ivs}, b{&b_ivs};
  SDF::Subtract<Mock, Mock> s(a, b);

  sdf_interval_detail::expect_spans<256, 128>("many minuend spans", s, 0, a_ivs,
                                              1e-4f);
}

// ============================================================================
// Intersection — max(A, B)
// ============================================================================

/** @brief Verifies Intersection is inside only where both children are inside. */
inline void test_intersection_requires_both_inside() {
  SDF::Line la(math::Vector(1, 0, 0), math::Vector(0, 0, 1), 0.3f);
  SDF::Line lb(math::Vector(1, 0, 0), math::Vector(0, 1, 0), 0.3f);
  SDF::Intersection<SDF::Line, SDF::Line> inter(la, lb);

  // Endpoint a is on both arcs.
  math::Vector a(1, 0, 0);
  auto r = SDF::distance_of(inter, a);
  HS_EXPECT_TRUE(r.dist < 0.0f);

  math::Vector far_pt(-1, 0, 0);
  auto r2 = SDF::distance_of(inter, far_pt);
  HS_EXPECT_TRUE(r2.dist > 0.0f);

  const math::Vector only_a = math::Vector(1, 0, 1).normalized();
  const math::Vector only_b = math::Vector(1, 1, 0).normalized();
  HS_EXPECT_LT(SDF::distance_of(la, only_a).dist, 0.0f);
  HS_EXPECT_GT(SDF::distance_of(lb, only_a).dist, 0.0f);
  HS_EXPECT_GT(SDF::distance_of(inter, only_a).dist, 0.0f);
  HS_EXPECT_GT(SDF::distance_of(la, only_b).dist, 0.0f);
  HS_EXPECT_LT(SDF::distance_of(lb, only_b).dist, 0.0f);
  HS_EXPECT_GT(SDF::distance_of(inter, only_b).dist, 0.0f);
}

/**
 * @brief Verifies an UNSORTED multi-interval child still yields every overlap.
 * @details Intersection's merge-sweep advances the child lists in start order,
 *   so it sorts the seam-split lists itself before sweeping them.
 */
inline void test_intersection_unsorted_child_yields_every_overlap() {
  using P = std::pair<float, float>;
  using Mock = sdf_interval_detail::MockIntervalShape;
  std::vector<P> a_ivs = {{0.0f, 100.0f}};
  std::vector<P> b_ivs = {{60.0f, 80.0f}, {20.0f, 40.0f}}; // unsorted, multi
  Mock a{&a_ivs}, b{&b_ivs};
  SDF::Intersection<Mock, Mock> s(a, b);

  const std::pair<float, float> EXPECTED[] = {{20.0f, 40.0f}, {60.0f, 80.0f}};
  sdf_interval_detail::expect_spans<256, 128>("unsorted overlap", s, 0,
                                              EXPECTED, 1e-4f);
  const P point[] = {{8, 8}};
  a_ivs = {{8, 8}};
  b_ivs = {{7, 10}};
  sdf_interval_detail::expect_spans<256, 128>("point in range", s, 0, point,
                                              0.0f);
  a_ivs.swap(b_ivs);
  sdf_interval_detail::expect_spans<256, 128>("range around point", s, 0, point,
                                              0.0f);
  a_ivs = b_ivs;
  sdf_interval_detail::expect_spans<256, 128>("equal points", s, 0, point,
                                              0.0f);
}

/**
 * @brief Verifies a full-width child intersected with the other replays the other's intervals.
 * @details When one child falls back to a full-width scan, the intersection is
 *   just the other child's intervals.
 */
inline void test_intersection_full_width_child_replays_other() {
  using P = std::pair<float, float>;
  using MockI = sdf_interval_detail::MockIntervalShape;
  using MockF = sdf_interval_detail::MockFullWidthShape;
  std::vector<P> ivs = {{60.0f, 80.0f},
                        {20.0f, 40.0f}}; // multi, emission order
  MockI shape{&ivs};
  MockF full;

  {
    SDF::Intersection<MockF, MockI> s(full, shape);
    const std::pair<float, float> EXPECTED[] = {{60.0f, 80.0f}, {20.0f, 40.0f}};
    sdf_interval_detail::expect_spans<256, 128>("full-width A replays B", s, 0,
                                                EXPECTED, 1e-4f);
  }

  // Symmetric: A has intervals, B full-width.
  {
    SDF::Intersection<MockI, MockF> s(shape, full);
    const std::pair<float, float> EXPECTED[] = {{60.0f, 80.0f}, {20.0f, 40.0f}};
    sdf_interval_detail::expect_spans<256, 128>("full-width B replays A", s, 0,
                                                EXPECTED, 1e-4f);
  }

  // Both fall back -> full-scan fallback (return false).
  {
    SDF::Intersection<MockF, MockF> s(full, full);
    std::vector<P> out;
    bool ok = s.get_horizontal_intervals<256, 128>(
        0, [&](float st, float en) { out.push_back({st, en}); });
    HS_EXPECT_FALSE(ok);
    HS_EXPECT_EQ(out.size(), static_cast<size_t>(0));
  }
}

/**
 * @brief Verifies Intersection emits nothing whenever it requests a full-row scan.
 * @details The interval protocol pairs a false return with an empty emission.
 *   Driven by a child that itself violates the protocol.
 */
inline void test_intersection_full_scan_emits_no_spans() {
  using P = std::pair<float, float>;
  using MockE = sdf_interval_detail::MockEmitThenFullWidthShape;
  using MockF = sdf_interval_detail::MockFullWidthShape;
  MockE emitting;
  MockF full;

  {
    SDF::Intersection<MockF, MockE> s(full, emitting);
    std::vector<P> out;
    bool ok = s.get_horizontal_intervals<256, 128>(
        0, [&](float st, float en) { out.push_back({st, en}); });
    HS_EXPECT_FALSE(ok);
    HS_EXPECT_EQ(out.size(), static_cast<size_t>(0));
  }

  {
    SDF::Intersection<MockE, MockF> s(emitting, full);
    std::vector<P> out;
    bool ok = s.get_horizontal_intervals<256, 128>(
        0, [&](float st, float en) { out.push_back({st, en}); });
    HS_EXPECT_FALSE(ok);
    HS_EXPECT_EQ(out.size(), static_cast<size_t>(0));
  }
}

/**
 * @brief Verifies a seam-straddling band shared by both children is intersected across wrap frames.
 * @details A emits the seam band as [-10, 10]; B emits the SAME physical band as
 *   [W-10, W+10]. After normalizing both into [0, W) the bands coincide and the
 *   intersection is the full shared band, split at the seam.
 */
inline void test_intersection_seam_straddle_overlaps_across_wrap_frames() {
  using P = std::pair<float, float>;
  using Mock = sdf_interval_detail::MockIntervalShape;
  std::vector<P> a_ivs = {{-10.0f, 10.0f}};  // seam band, negative frame
  std::vector<P> b_ivs = {{246.0f, 266.0f}}; // same band, [W,2W) frame (W=256)
  Mock a{&a_ivs}, b{&b_ivs};
  SDF::Intersection<Mock, Mock> s(a, b);

  const std::pair<float, float> EXPECTED[] = {{0.0f, 10.0f}, {246.0f, 256.0f}};
  sdf_interval_detail::expect_spans<256, 128>("seam straddle wrap frames", s, 0,
                                              EXPECTED, 1e-5f);
}

// ============================================================================
// SmoothUnion — blends at the boundary
// ============================================================================

/** @brief Verifies that away from the blend zone, SmoothUnion's distance equals the hard Union's. */
inline void test_smooth_union_matches_union_far_from_boundary() {
  SDF::Line la(math::Vector(1, 0, 0), math::Vector(0, 0, 1), 0.1f);
  SDF::Line lb(math::Vector(-1, 0, 0), math::Vector(0, 0, -1), 0.1f);
  SDF::Union<SDF::Line, SDF::Line> u(la, lb);
  SDF::SmoothUnion<SDF::Line, SDF::Line> su(la, lb, /*k*/ 0.05f);

  math::Vector mid_a =
      ((math::Vector(1, 0, 0) + math::Vector(0, 0, 1)) * 0.5f).normalized();
  auto r_hard = SDF::distance_of(u, mid_a);
  auto r_soft = SDF::distance_of(su, mid_a);
  HS_EXPECT_NEAR(r_hard.dist, r_soft.dist, 1e-3f);
}

/**
 * @brief Verifies the cubic smin blend term inside the blend band.
 * @details Where |dA - dB| < k the smooth distance dips below min(dA, dB) by
 *   the expected m; outside the band it collapses to the hard min.
 */
inline void test_smooth_union_blends_inside_band() {
  SDF::Line la(math::Vector(1, 0, 0), math::Vector(0, 0, 1), 0.1f);
  SDF::Line lb(math::Vector(-1, 0, 0), math::Vector(0, 0, -1), 0.1f);
  const float K = 0.5f;
  SDF::SmoothUnion<SDF::Line, SDF::Line> su(la, lb, K);

  // Both arcs lie in the y=0 plane, so the north pole is equidistant from both
  // (|dA - dB| ≈ 0), maximizing the cubic blend (h == 1, m == k/6).
  math::Vector p(0, 1, 0);
  float dA = SDF::distance_of(la, p).dist;
  float dB = SDF::distance_of(lb, p).dist;
  HS_EXPECT_TRUE(std::abs(dA - dB) < K);

  float h = std::max(K - std::abs(dA - dB), 0.0f) / K;
  float m = h * h * h * K * (1.0f / 6.0f);
  float soft = SDF::distance_of(su, p).dist;
  HS_EXPECT_NEAR(soft, std::min(dA, dB) - m, 1e-4f);
  HS_EXPECT_LT(soft, std::min(dA, dB) - 1e-4f);
  // Independent of the cubic: the smooth min never rises above the hard min,
  // and k/6 is the deepest it can dip below it anywhere.
  HS_EXPECT_LE(soft, std::min(dA, dB) + 1e-5f);
  HS_EXPECT_GE(soft, std::min(dA, dB) - K * (1.0f / 6.0f) - 1e-5f);

  // Outside the band the blend vanishes and collapses to the hard min.
  math::Vector q =
      ((math::Vector(1, 0, 0) + math::Vector(0, 0, 1)) * 0.5f).normalized();
  float qA = SDF::distance_of(la, q).dist;
  float qB = SDF::distance_of(lb, q).dist;
  HS_EXPECT_TRUE(std::abs(qA - qB) >= K);
  HS_EXPECT_NEAR(SDF::distance_of(su, q).dist, std::min(qA, qB), 1e-5f);
}

/**
 * @brief Verifies SmoothUnion solidity follows its children.
 * @details Two strokes take the soft falloff path, two solids the hard 1-px
 *   silhouette path, and a solid with a stroke resolves the path per sample.
 */
inline void test_smooth_union_solidity_follows_children() {
  static_assert(!SDF::SmoothUnion<SDF::Line, SDF::Line>::is_solid,
                "two strokes -> falloff path");
  static_assert(
      SDF::SmoothUnion<SDF::PlanarPolygon, SDF::PlanarPolygon>::is_solid,
      "two solids -> silhouette path");
  using Mixed = SDF::SmoothUnion<SDF::PlanarPolygon, SDF::Line>;
  static_assert(Mixed::MIXED_SOLIDITY && !Mixed::is_solid,
                "solid and stroke -> per-sample path");
}

/**
 * @brief Verifies the blendability trait tracks which shapes clamp to the far
 *   sentinel, and that every combinator blends only when each child does --
 *   including Subtract, whose is_solid tracks the minuend alone.
 * @details A shape that reports the far sentinel outside its reject band reads
 *   it on both sides of a weld, collapsing SmoothUnion to Union.
 */
inline void test_sentinel_clampers_are_not_blendable() {
  static_assert(!SDF::blends_smoothly<SDF::Ring>);
  static_assert(!SDF::blends_smoothly<SDF::DistortedRing>);
  static_assert(!SDF::blends_smoothly<SDF::FlatDistortedRing>);
  static_assert(!SDF::blends_smoothly<SDF::PreparedFace>);
  static_assert(SDF::blends_smoothly<SDF::Line>);
  static_assert(SDF::blends_smoothly<SDF::PlanarPolygon>);
  static_assert(SDF::blends_smoothly<SDF::SphericalPolygon>);
  static_assert(SDF::blends_smoothly<SDF::Star>);
  static_assert(SDF::blends_smoothly<SDF::Flower>);
  static_assert(!SDF::blends_smoothly<SDF::Union<SDF::Line, SDF::Ring>>);
  static_assert(SDF::blends_smoothly<SDF::Union<SDF::Line, SDF::Line>>);
  static_assert(!SDF::blends_smoothly<SDF::AngularRepeat<SDF::Ring>>);
  static_assert(SDF::blends_smoothly<SDF::AngularRepeat<SDF::Line>>);
  static_assert(!SDF::blends_smoothly<SDF::SmoothUnion<SDF::Line, SDF::Ring>>);
  static_assert(SDF::blends_smoothly<SDF::SmoothUnion<SDF::Line, SDF::Line>>);
  static_assert(!SDF::blends_smoothly<SDF::Intersection<SDF::Line, SDF::Ring>>);
  static_assert(SDF::blends_smoothly<SDF::Intersection<SDF::Line, SDF::Line>>);
  static_assert(!SDF::blends_smoothly<SDF::Subtract<SDF::Line, SDF::Ring>>);
  static_assert(!SDF::blends_smoothly<SDF::Subtract<SDF::Ring, SDF::Line>>);
  static_assert(SDF::blends_smoothly<SDF::Subtract<SDF::Line, SDF::Line>>);
}

/**
 * @brief Verifies the CSG combinators reject a temporary child.
 * @details Every combinator holds its children by reference.
 */
inline void test_csg_combinators_reject_temporary_children() {
  using L = SDF::Line;
  using Poly = SDF::PlanarPolygon;
  static_assert(std::is_constructible_v<SDF::Union<L, L>, L &, L &>);
  static_assert(!std::is_constructible_v<SDF::Union<L, L>, L &&, L &>);
  static_assert(!std::is_constructible_v<SDF::Union<L, L>, L &, L &&>);
  static_assert(!std::is_constructible_v<SDF::Union<L, L>, L &&, L &&>);

  static_assert(
      std::is_constructible_v<SDF::SmoothUnion<L, L>, L &, L &, float>);
  static_assert(
      !std::is_constructible_v<SDF::SmoothUnion<L, L>, L &&, L &, float>);
  static_assert(
      !std::is_constructible_v<SDF::SmoothUnion<L, L>, L &, L &&, float>);

  static_assert(std::is_constructible_v<SDF::Subtract<Poly, L>, Poly &, L &>);
  static_assert(!std::is_constructible_v<SDF::Subtract<Poly, L>, Poly &&, L &>);
  static_assert(!std::is_constructible_v<SDF::Subtract<Poly, L>, Poly &, L &&>);

  static_assert(std::is_constructible_v<SDF::Intersection<L, L>, L &, L &>);
  static_assert(!std::is_constructible_v<SDF::Intersection<L, L>, L &&, L &>);
  static_assert(!std::is_constructible_v<SDF::Intersection<L, L>, L &, L &&>);

  // AngularRepeat copies its axis, so only the child rejects a temporary.
  static_assert(std::is_constructible_v<SDF::AngularRepeat<L>, L &, int>);
  static_assert(!std::is_constructible_v<SDF::AngularRepeat<L>, L &&, int>);
  static_assert(std::is_constructible_v<SDF::AngularRepeat<L>, L &, int,
                                        math::Vector &&>);
  static_assert(!std::is_constructible_v<SDF::AngularRepeat<L>, L &&, int,
                                         math::Vector &&>);
}

/**
 * @brief Verifies Union coalesces two overlapping child intervals into one span.
 */
inline void test_union_merges_overlapping_intervals() {
  using P = std::pair<float, float>;
  using Mock = sdf_interval_detail::MockIntervalShape;
  std::vector<P> a_ivs = {{0.0f, 40.0f}};
  std::vector<P> b_ivs = {{30.0f, 70.0f}};
  Mock a{&a_ivs}, b{&b_ivs};
  SDF::Union<Mock, Mock> u(a, b);

  const std::pair<float, float> EXPECTED[] = {{0.0f, 70.0f}};
  sdf_interval_detail::expect_spans<256, 128>("overlap merge", u, 0, EXPECTED,
                                              1e-4f);
}

/**
 * @brief Verifies Union welds a seam-straddling span with an overlapping one.
 * @details A's [-10,6] straddles θ=0 in the negative frame.
 */
inline void test_union_seam_straddle_merges_overlapping_intervals() {
  using P = std::pair<float, float>;
  using Mock = sdf_interval_detail::MockIntervalShape;
  std::vector<P> a_ivs = {{-10.0f, 6.0f}};
  std::vector<P> b_ivs = {{2.0f, 12.0f}};
  Mock a{&a_ivs}, b{&b_ivs};
  SDF::Union<Mock, Mock> u(a, b);

  const std::pair<float, float> EXPECTED[] = {{-10.0f, 12.0f}};
  sdf_interval_detail::expect_spans<256, 128>("seam weld", u, 0, EXPECTED,
                                              1e-4f);
}

/**
 * @brief Verifies three- and four-way nested Unions of real leaves compile and
 *        emit every child arc.
 * @details Nesting depth is gated by sdf_max_spans. Four coaxial rings at
 *   disjoint radii cross an equatorial row in 8 disjoint spans.
 */
inline void test_nested_union_emits_every_child_arc() {
  using P = std::pair<float, float>;
  constexpr int W = 256, H = 128;
  // Ring axis along +X so the row math has a non-degenerate horizontal
  // projection (a +Y axis full-row scans instead).
  const math::Basis B{math::Vector(0, 1, 0), math::Vector(1, 0, 0),
                      math::Vector(0, 0, 1)};
  SDF::Ring r1(B, 0.4f, 0.05f), r2(B, 0.6f, 0.05f);
  SDF::Ring r3(B, 0.8f, 0.05f), r4(B, 1.0f, 0.05f);

  using U2 = SDF::Union<SDF::Ring, SDF::Ring>;
  using U3 = SDF::Union<U2, SDF::Ring>;
  using U4 = SDF::Union<U2, U2>;
  static_assert(SDF::sdf_max_spans<SDF::Ring>::value == 2);
  static_assert(SDF::sdf_max_spans<U3>::value == 6);
  static_assert(SDF::sdf_max_spans<U4>::value == 8);
  // Under Intersection, each child must fit one IntervalBuffer.
  static_assert(sizeof(SDF::Intersection<U2, U2>) > 0);

  U2 u_lo(r1, r2), u_hi(r3, r4);
  U3 u3(u_lo, r3);
  U4 u4(u_lo, u_hi);

  std::vector<P> out3, out4;
  bool ok3 = u3.get_horizontal_intervals<W, H>(
      H / 2, [&](float st, float en) { out3.push_back({st, en}); });
  bool ok4 = u4.get_horizontal_intervals<W, H>(
      H / 2, [&](float st, float en) { out4.push_back({st, en}); });
  HS_EXPECT_TRUE(ok3);
  HS_EXPECT_TRUE(ok4);

  HS_EXPECT_EQ(out3.size(), static_cast<size_t>(6));
  HS_EXPECT_EQ(out4.size(), static_cast<size_t>(8));
  for (size_t i = 1; i < out4.size(); ++i)
    HS_EXPECT_TRUE(out4[i - 1].second < out4[i].first);
}

/**
 * @brief Verifies SmoothUnion's k-padded union welds a seam-straddling span
 *        with an overlapping one.
 * @details Each child interval is inflated by pad_px = k·W/(2π·sinφ) before the
 *   merge; a band straddling θ=0 and an overlapping in-frame band must coalesce
 *   to one padded span.
 */
inline void test_smooth_union_seam_straddle_merges_padded_intervals() {
  using P = std::pair<float, float>;
  using Mock = sdf_interval_detail::MockIntervalShape;
  constexpr int W = 256, H = 128;
  math::init_geometry_luts<W, H>();
  const int ROW = H / 2; // equatorial row: sinφ ≈ 1, pad ≈ k·W/(2π)
  const float K = 0.02f;
  const float sin_phi = math::TrigLUT<W, H>::sin_phi[ROW];
  const float pad =
      std::min(K * W / (2.0f * math::PI_F) / sin_phi, static_cast<float>(W));
  std::vector<P> a_ivs = {{-10.0f, 6.0f}};
  std::vector<P> b_ivs = {{2.0f, 12.0f}};
  Mock a{&a_ivs}, b{&b_ivs};
  SDF::SmoothUnion<Mock, Mock> su(a, b, K);

  std::vector<P> out;
  bool ok = su.get_horizontal_intervals<W, H>(
      ROW, [&](float st, float en) { out.push_back({st, en}); });
  HS_EXPECT_TRUE(ok);
  HS_EXPECT_SIZE_OR_RETURN(out, 1);
  HS_EXPECT_NEAR(out[0].first, -10.0f - pad, 1e-4f);
  HS_EXPECT_NEAR(out[0].second, 12.0f + pad, 1e-4f);
  // Independent of the pad formula: the weld must cover both raw spans and
  // widen past their union in both directions.
  HS_EXPECT_LT(out[0].first, -10.0f);
  HS_EXPECT_GT(out[0].second, 12.0f);
}

/**
 * @brief Verifies the weld pad widens toward the poles by the 1/sinφ factor.
 * @details A point interval's emitted span is exactly twice the row pad, so a
 *   near-pole row (small sinφ) must yield a strictly wider span than the equator.
 */
inline void test_smooth_union_pad_widens_toward_pole() {
  using P = std::pair<float, float>;
  using Mock = sdf_interval_detail::MockIntervalShape;
  constexpr int W = 256, H = 128;
  math::init_geometry_luts<W, H>();
  const float K = 0.05f;
  std::vector<P> ivs = {{100.0f, 100.0f}}; // a point; only the pad sets width
  Mock a{&ivs}, b{&ivs};
  SDF::SmoothUnion<Mock, Mock> su(a, b, K);

  auto span_at = [&](int row) {
    std::vector<P> out;
    const bool handled = su.get_horizontal_intervals<W, H>(
        row, [&](float st, float en) { out.push_back({st, en}); });
    HS_EXPECT_TRUE(handled);
    if (!handled)
      return -1.0f;
    return out.empty() ? 0.0f : out[0].second - out[0].first;
  };
  const int near_pole = su.pad_rows<H>() + 4;
  const float pole_span = span_at(near_pole);
  HS_EXPECT_GT(pole_span, span_at(H / 2));
  HS_EXPECT_NEAR(pole_span,
                 2.0f * fminf(K * W / math::TWO_PI_F /
                                  math::TrigLUT<W, H>::sin_phi[near_pole],
                              static_cast<float>(W)),
                 1e-3f);
}

// ============================================================================
// AngularRepeat — folds azimuth into N sectors
// ============================================================================

/** @brief Verifies AngularRepeat agrees with the base shape in the canonical (zero-angle) sector. */
inline void test_angular_repeat_matches_base_at_zero_angle() {
  SDF::Line ln(math::Vector(1, 0, 0), math::Vector(0.7071f, 0, 0.7071f), 0.05f);
  SDF::AngularRepeat<SDF::Line> rep(ln, /*reps*/ 4, math::Vector(0, 1, 0));

  math::Vector mid =
      ((math::Vector(1, 0, 0) + math::Vector(0.7071f, 0, 0.7071f)) * 0.5f)
          .normalized();
  auto r_base = SDF::distance_of(ln, mid);
  auto r_rep = SDF::distance_of(rep, mid);
  HS_EXPECT_TRUE(r_rep.dist < 0.0f);
  HS_EXPECT_NEAR(r_rep.dist, r_base.dist, 1e-3f);
}

/** @brief Verifies AngularRepeat folds a line in the canonical sector into a folded copy. */
inline void test_angular_repeat_creates_copies() {
  SDF::Line ln(math::Vector(1, 0, 0), math::Vector(0.7071f, 0, 0.7071f), 0.05f);
  SDF::AngularRepeat<SDF::Line> rep(ln, 4, math::Vector(0, 1, 0));

  // Rotate the midpoint by one sector (90° around Y) onto a folded copy.
  math::Vector mid =
      ((math::Vector(1, 0, 0) + math::Vector(0.7071f, 0, 0.7071f)) * 0.5f)
          .normalized();
  math::Quaternion q90 =
      math::make_rotation(math::Vector(0, 1, 0), math::PI_F * 0.5f);
  math::Vector mid_rot = math::rotate(mid, q90);

  auto r = SDF::distance_of(rep, mid_rot);
  HS_EXPECT_TRUE(r.dist < 0.0f);
}

/**
 * @brief Verifies AngularRepeat's child UV (t) is sector-local, not global.
 * @details distance() folds p into one sector before evaluating the child, so
 *   a point and its copy one full sector away share a t.
 */
inline void test_angular_repeat_t_is_sector_local() {
  math::Basis b = equator_basis();
  SDF::Ring ring(b, 1.0f, 0.1f);
  const int REPS = 4;
  SDF::AngularRepeat<SDF::Ring> rep(ring, REPS, math::Vector(0, 1, 0));

  // A point at 30° azimuth (inside sector 0, off a boundary) and its copy one
  // sector away.
  float az = math::PI_F / 6.0f;
  math::Vector p(cosf(az), 0.0f, sinf(az));
  math::Quaternion q_sector =
      math::make_rotation(math::Vector(0, 1, 0), 2 * math::PI_F / REPS);
  math::Vector p2 = math::rotate(p, q_sector);

  // The un-repeated ring sees two global azimuths one sector apart (sign is
  // handedness-dependent, so compare the wrapped gap).
  float t_global_1 = SDF::distance_of(ring, p).t;
  float t_global_2 = SDF::distance_of(ring, p2).t;
  float dg = t_global_2 - t_global_1;
  dg -= floorf(dg);
  HS_EXPECT_NEAR(std::min(dg, 1.0f - dg), 1.0f / REPS, 1e-3f);

  // The repeated shape folds both into the same sector → identical sector-local t.
  float t_rep_1 = SDF::distance_of(rep, p).t;
  float t_rep_2 = SDF::distance_of(rep, p2).t;
  HS_EXPECT_NEAR(t_rep_1, t_rep_2, 1e-3f);
  HS_EXPECT_NEAR(t_rep_1, t_global_1, 1e-3f);
}

/** @brief Union and smooth union preserve either child's full-row request. */
inline void test_union_preserves_full_width_fallback() {
  using namespace sdf_interval_detail;
  const std::vector<std::pair<float, float>> spans{{20, 40}};
  const MockIntervalShape intervals{&spans};
  const auto check = [&](const auto &full) {
    const auto expect_fallback = [](const auto &shape) {
      int spans_emitted = 0;
      const bool handled = shape.template get_horizontal_intervals<256, 128>(
          64, [&](float, float) { ++spans_emitted; });
      HS_EXPECT_FALSE(handled);
      HS_EXPECT_EQ(spans_emitted, 0);
    };
    expect_fallback(SDF::Union(intervals, full));
    expect_fallback(SDF::Union(full, intervals));
    expect_fallback(SDF::SmoothUnion(intervals, full, 0.1f));
    expect_fallback(SDF::SmoothUnion(full, intervals, 0.1f));
  };
  check(MockFullWidthShape{});
  check(MockEmitThenFullWidthShape{});
}

} // namespace hs_test::sdf_tests
