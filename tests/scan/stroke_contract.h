/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Stroke contract test cases and fixtures. */

#include "core/math/scalar_kernels.h"
#include "tests/scan/context.h"

namespace hs_test::scan_tests {

// ============================================================================
// Scan shader v2 contract, CSG stretch and stroke AA
// ============================================================================

/**
 * @brief Capturing plot sink that records the alpha process_pixel forwards.
 * @details Bypasses the canvas-blend round trip. The recorded alpha is
 * frag.alpha times the AA alpha (scan_alpha_at pins frag.alpha to 1); count
 * tracks whether the pixel was drawn at all.
 */
struct AlphaSink {
  float last_alpha =
      -1.0f;     /**< Alpha forwarded by the most recent plot, -1 if none. */
  int count = 0; /**< Number of times plot() was invoked. */
  /**
   * @brief Records the forwarded alpha and increments the plot count.
   * @param a Alpha forwarded by process_pixel.
   */
  void plot(Canvas &, int, int, const Pixel &, float, float a) {
    last_alpha = a;
    ++count;
  }
};

/**
 * @brief Runs process_pixel for a shape at a surface point and returns its AA alpha.
 * @tparam W Canvas width in pixels.
 * @tparam H Canvas height in pixels.
 * @param shape SDF shape to rasterize at the sample point.
 * @param p Surface point on the unit sphere to evaluate.
 * @param c Canvas providing clip and projection context.
 * @param count Optional out-param; receives how many times the pixel was plotted (0 or 1).
 * @return The forwarded AA alpha, or -1 if the pixel was not drawn.
 */
template <int W, int H>
inline float scan_alpha_at(const auto &shape, const math::Vector &p, Canvas &c,
                           int *count = nullptr) {
  AlphaSink sink;
  SDF::DistanceResult res;
  Fragment frag;
  Scan::process_pixel<W, H, false>(
      0, 0, p, sink, c, shape,
      [](const math::Vector &, Fragment &f) {
        f.color = Color4(Pixel(60000, 60000, 60000), 1.0f);
      },
      /*debug_bb=*/false, res, frag);
  if (count)
    *count = sink.count;
  return sink.last_alpha;
}

/**
 * @brief Verifies Scan's v2 contract for stroke and solid shaders.
 * @details A stroke shader that writes v2 as alpha produces coverage squared
 * at the sink; solid shaders receive zero.
 */
inline void test_scan_shader_v2_contract() {
  constexpr int W = 288, H = 144;
  hs_test::StubEffect fx(W, H);
  Canvas canvas(fx);
  math::Basis basis = math::make_basis(math::Quaternion(), math::Y_AXIS);
  constexpr float RADIUS = 0.5f;
  constexpr float THICKNESS = 0.1f;
  const float PHI = RADIUS * (math::PI_F / 2.0f) + THICKNESS * 0.5f;
  const math::Vector p(sinf(PHI), cosf(PHI), 0.0f);
  SDF::Ring ring(Render::Ring(basis, RADIUS), THICKNESS);

  SDF::DistanceResult expected_result;
  ring.distance<false>(p, expected_result);
  const float expected_coverage =
      math::quintic_kernel(-expected_result.dist / expected_result.size);
  const float raw_dist_factor = math::quintic_kernel(
      1.0f -
      hs::clamp(expected_result.raw_dist / expected_result.size, 0.0f, 1.0f));

  AlphaSink sink;
  SDF::DistanceResult result;
  Fragment frag;
  float shader_coverage = -1.0f;
  Scan::process_pixel<W, H, false>(
      0, 0, p, sink, canvas, ring,
      [&](const math::Vector &, Fragment &f) {
        shader_coverage = f.v2;
        f.color = Color4(Pixel(60000, 60000, 60000), f.v2);
      },
      false, result, frag);

  HS_EXPECT_EQ(sink.count, 1);
  HS_EXPECT_GT(expected_coverage, 0.1f);
  HS_EXPECT_LT(expected_coverage, 0.9f);
  HS_EXPECT_NEAR(shader_coverage, expected_coverage, 1e-6f);
  HS_EXPECT_NEAR(sink.last_alpha, expected_coverage * expected_coverage, 1e-6f);
  HS_EXPECT_NEAR(sink.last_alpha, expected_coverage * raw_dist_factor, 2e-6f);

  SDF::PlanarPolygon solid(
      Render::Polygon(basis, 0.5f / (math::PI_F / 2.0f), 6));
  AlphaSink solid_sink;
  float solid_v2 = -1.0f;
  Scan::process_pixel<W, H, false>(
      0, 0, basis.v, solid_sink, canvas, solid,
      [&](const math::Vector &, Fragment &f) {
        solid_v2 = f.v2;
        f.color = Color4(Pixel(60000, 60000, 60000), 1.0f);
      },
      false, result, frag);
  HS_EXPECT_EQ(solid_sink.count, 1);
  HS_EXPECT_EQ(solid_v2, 0.0f);
}

/** @brief Metadata fixture for CSG distance-report stretch forwarding. */
struct CsgStretchFixture {
  static constexpr bool is_solid = true;        ///< Models a filled shape.
  static constexpr bool BLENDS_SMOOTHLY = true; ///< Supports smooth unions.
  float stretch; ///< Distance stretch reported to the parent.

  /**
   * @brief Reads the fixture's distance stretch.
   * @param shape Fixture to query.
   * @return Configured stretch factor.
   */
  friend float report_stretch(const CsgStretchFixture &shape) {
    return shape.stretch;
  }
};

/**
 * @brief Supplies differently sized prepared faces for stretch and settle probes.
 * @tparam Check Face-pair callback type.
 * @param check Receives the small face followed by the large face.
 */
template <typename Check> inline void with_stretch_faces(Check check) {
  constexpr int H = 144;
  const math::Basis basis =
      math::make_basis(math::Quaternion(), math::Vector(0, 1, 0));
  math::Vector small_verts[3], large_verts[3];
  uint16_t small_idx[3], large_idx[3];
  build_regular_face(basis, 3, 0.15f, 0.0f, small_verts, small_idx, 0.0f);
  build_regular_face(basis, 3, 0.90f, 0.0f, large_verts, large_idx, 0.0f);
  static SDF::FaceScratchBuffer small_scratch, large_scratch;
  const SDF::PreparedFace small(std::span<const math::Vector>(small_verts, 3),
                                std::span<const uint16_t>(small_idx, 3),
                                small_scratch, math::LatitudeGeometry(H), H,
                                nullptr, nullptr, SDF::BOUNDS_MARGIN);
  const SDF::PreparedFace large(std::span<const math::Vector>(large_verts, 3),
                                std::span<const uint16_t>(large_idx, 3),
                                large_scratch, math::LatitudeGeometry(H), H,
                                nullptr, nullptr, SDF::BOUNDS_MARGIN);

  check(small, large);
}

/** @brief Settle-block classification respects the prepared-face reject margin. */
inline void test_pole_lod_settle_block_respects_reject_margin() {
  with_stretch_faces([](const auto &small, const auto &large) {
    constexpr float MARGIN = SDF::reject_margin<SDF::PreparedFace>;
    HS_EXPECT_EQ((Scan::pole_lod_settle_block<96, true>(
                     SDF::FAR_SENTINEL, (0.6f * MARGIN), 2, 1.0f, small)),
                 Scan::BlockSettle::CLEAR);
    HS_EXPECT_EQ((Scan::pole_lod_settle_block<96, true>(
                     SDF::FAR_SENTINEL, (0.2f * MARGIN), 2, 1.0f, small)),
                 Scan::BlockSettle::CLEAR);
    HS_EXPECT_EQ((Scan::pole_lod_settle_block<96, true>(
                     SDF::FAR_SENTINEL, (1.1f * MARGIN), 2, 1.0f, small)),
                 Scan::BlockSettle::PER_COLUMN);
    HS_EXPECT_EQ((Scan::pole_lod_settle_block<96, true>(
                     (0.7f * MARGIN), (0.6f * MARGIN), 2, 1.0f, small)),
                 Scan::BlockSettle::CLEAR);
    HS_EXPECT_EQ((Scan::pole_lod_settle_block<96, true>(
                     -(0.7f * MARGIN), (0.6f * MARGIN), 2, 1.0f, small)),
                 Scan::BlockSettle::INTERIOR);
    const SDF::Union<SDF::PreparedFace, SDF::PreparedFace> combined{small,
                                                                    large};
    HS_EXPECT_EQ((Scan::pole_lod_settle_block<96, true>(
                     SDF::FAR_SENTINEL, (0.6f * MARGIN), 2, 1.0f, combined)),
                 Scan::BlockSettle::CLEAR);
    HS_EXPECT_EQ((Scan::pole_lod_settle_block<96, true>(
                     (0.7f * MARGIN), (0.6f * MARGIN), 2, 1.0f, combined)),
                 Scan::BlockSettle::CLEAR);
    HS_EXPECT_EQ((Scan::pole_lod_settle_block<96, true>(
                     -(0.7f * MARGIN), (0.6f * MARGIN), 2, 1.0f, combined)),
                 Scan::BlockSettle::INTERIOR);
  });
}

/** @brief CSG forwards the larger child distance-report stretch. */
inline void test_report_stretch_forwards_through_csg() {
  with_stretch_faces([](const auto &small, const auto &large) {
    const float small_stretch = Scan::report_stretch(small);
    const float large_stretch = Scan::report_stretch(large);
    HS_EXPECT_GT(large_stretch, small_stretch);

    HS_EXPECT_EQ(
        Scan::report_stretch(
            SDF::Union<SDF::PreparedFace, SDF::PreparedFace>{small, large}),
        large_stretch);
    HS_EXPECT_EQ(
        Scan::report_stretch(
            SDF::Union<SDF::PreparedFace, SDF::PreparedFace>{large, small}),
        large_stretch);
    HS_EXPECT_EQ(Scan::report_stretch(
                     SDF::Intersection<SDF::PreparedFace, SDF::PreparedFace>{
                         small, large}),
                 large_stretch);
    HS_EXPECT_EQ(
        Scan::report_stretch(
            SDF::Subtract<SDF::PreparedFace, SDF::PreparedFace>{small, large}),
        large_stretch);
    HS_EXPECT_EQ(Scan::report_stretch(
                     SDF::Intersection<SDF::PreparedFace, SDF::PreparedFace>{
                         large, small}),
                 large_stretch);
    HS_EXPECT_EQ(
        Scan::report_stretch(
            SDF::Subtract<SDF::PreparedFace, SDF::PreparedFace>{large, small}),
        large_stretch);
    const CsgStretchFixture smooth_small{small_stretch},
        smooth_large{large_stretch};
    HS_EXPECT_EQ(Scan::report_stretch(
                     SDF::SmoothUnion<CsgStretchFixture, CsgStretchFixture>{
                         smooth_small, smooth_large, 0.1f}),
                 large_stretch);
    HS_EXPECT_EQ(Scan::report_stretch(
                     SDF::SmoothUnion<CsgStretchFixture, CsgStretchFixture>{
                         smooth_large, smooth_small, 0.1f}),
                 large_stretch);
    HS_EXPECT_EQ(Scan::report_stretch(SDF::AngularRepeat<SDF::PreparedFace>(
                     large, 3, math::Y_AXIS)),
                 large_stretch);
  });
}

/**
 * @brief Verifies a CSG composite renders each stroke with its own thickness.
 * @details A Union<thin, thick> evaluated at a point inside the thin stroke
 * yields the same AA alpha as the bare thin Line and a different alpha from the
 * bare thick Line.
 */
inline void test_csg_stroke_aa_uses_winning_child_thickness() {
  constexpr int W = 288, H = 144;
  hs_test::StubEffect fx(W, H);
  Canvas c(fx);

  const float THIN = 0.05f, THICK = 0.30f;
  // Thin line: equatorial arc +X -> +Z (great circle in the y=0 plane).
  SDF::Line thin_line(math::Vector(1, 0, 0), math::Vector(0, 0, 1), THIN);
  // The distant thick sibling makes sibling-max AA width observable while
  // the Union selects the thin line.
  SDF::Line thick_line(math::Vector(-1, 0, 0), math::Vector(0, 0, -1), THICK);
  SDF::Union<SDF::Line, SDF::Line> u(thin_line, thick_line);
  // Same geometry as `thin_line` but standalone, for the contrast check.
  SDF::Line thick_solo(math::Vector(1, 0, 0), math::Vector(0, 0, 1), THICK);

  static_assert(!SDF::Union<SDF::Line, SDF::Line>::is_solid,
                "a Union of strokes is not solid");

  // Point at geodesic distance 0.025 (half the thin thickness) north of the
  // thin arc, projecting to azimuth 45 deg (well inside the arc).
  const float DIST = 0.025f;
  math::Vector p(cosf(DIST) * cosf(math::PI_F / 4), sinf(DIST),
                 cosf(DIST) * sinf(math::PI_F / 4));

  int n_union = 0, n_bare = 0;
  float a_union = scan_alpha_at<W, H>(u, p, c, &n_union);
  float a_thin = scan_alpha_at<W, H>(thin_line, p, c, &n_bare);
  float a_thick = scan_alpha_at<W, H>(thick_solo, p, c);

  HS_EXPECT_EQ(n_union, 1);
  HS_EXPECT_EQ(n_bare, 1);
  // The composite reproduces the winning child's own AA.
  HS_EXPECT_NEAR(a_union, a_thin, 1e-4f);
  HS_EXPECT_GT(fabsf(a_thin - a_thick), 0.1f);
}

/**
 * @brief Rasterizes a shape with a constant opaque shader.
 * @tparam W Canvas width in columns.
 * @tparam H Canvas height in rows.
 * @param shape Shape to rasterize.
 * @return Each pixel's plotted alpha, 0 where nothing was plotted.
 */
template <int W, int H>
inline std::vector<float> scan_coverage(const auto &shape) {
  hs_test::StubEffect fx(W, H);
  CoverageCapture<W, H> capture;
  {
    Canvas c(fx);
    Scan::rasterize<W, H, false>(capture, c, shape,
                                 [](const math::Vector &, Fragment &f) {
                                   f.color = Color4(Pixel(60000, 0, 0), 1.0f);
                                 });
  }
  HS_EXPECT_EQ(capture.repeats, 0);
  return capture.alpha;
}

/** @brief A filled polygon and two strokes crossing its edge. */
struct MixedCsgFixture {
  math::Basis basis;       ///< Polygon frame.
  SDF::PlanarPolygon fill; ///< Solid child.
  SDF::Line stroke;        ///< Stroke crossing the polygon's edge.
  SDF::Line other;         ///< Second stroke, for nesting.
  /** @brief Places the fixture about a centre direction.
   *  @param center Polygon axis; the strokes run across it. */
  explicit MixedCsgFixture(const math::Vector &center)
      : basis(math::make_basis(math::Quaternion(), center)),
        fill(Render::Polygon(basis, 0.45f, 6)),
        stroke((basis.v - basis.u * 0.9f + basis.w * 0.2f).normalized(),
               (basis.v + basis.u * 0.9f + basis.w * 0.2f).normalized(), 0.12f),
        other((basis.v + basis.w * 0.9f).normalized(),
              (basis.v - basis.w * 0.9f + basis.u * 0.4f).normalized(), 0.08f) {
  }
};

/** @brief Centres for the mixed CSG fixtures: off the poles, and on one. */
inline const math::Vector MIXED_CSG_CENTERS[] = {
    math::Vector(1, 0.2f, 0.3f).normalized(), math::Y_AXIS};

/** @brief Verifies a filled shape and a stroke combine under CSG. */
inline void test_csg_mixed_solidity_compiles() {
  using Mixed = SDF::Union<SDF::PlanarPolygon, SDF::Line>;
  static_assert(Mixed::MIXED_SOLIDITY && !Mixed::is_solid);
  static_assert(SDF::mixed_solidity<SDF::Union<Mixed, SDF::Line>>);
  static_assert(SDF::mixed_solidity<SDF::Intersection<SDF::Line, Mixed>>);
  static_assert(SDF::mixed_solidity<SDF::Subtract<Mixed, SDF::PlanarPolygon>>);
  static_assert(SDF::mixed_solidity<SDF::AngularRepeat<Mixed>>);
  static_assert(
      !SDF::mixed_solidity<SDF::Subtract<SDF::PlanarPolygon, SDF::Line>>);
  static_assert(
      !SDF::mixed_solidity<SDF::Union<SDF::PlanarPolygon, SDF::PlanarPolygon>>);
  static_assert(SDF::Union<SDF::PlanarPolygon, SDF::PlanarPolygon>::is_solid);
  static_assert(!SDF::Union<SDF::Line, SDF::Line>::is_solid);
}

/**
 * @brief Verifies a mixed-solidity union draws each pixel at the larger of its
 *        children's separately drawn coverages.
 */
inline void test_csg_mixed_union_matches_max_composite() {
  constexpr int W = 96, H = 48;
  for (int c = 0; c < 2; ++c) {
    HS_CONTEXT("center", c);
    const MixedCsgFixture f(MIXED_CSG_CENTERS[c]);
    const SDF::Union<SDF::PlanarPolygon, SDF::Line> u(f.fill, f.stroke);
    const SDF::Union<decltype(u), SDF::Line> nested(u, f.other);
    const auto fill = scan_coverage<W, H>(f.fill);
    const auto stroke = scan_coverage<W, H>(f.stroke);
    const auto other = scan_coverage<W, H>(f.other);
    const auto actual = scan_coverage<W, H>(u);
    const auto actual_nested = scan_coverage<W, H>(nested);
    int overlap = 0;
    for (size_t i = 0; i < fill.size(); ++i) {
      HS_EXPECT_NEAR(actual[i], std::max(fill[i], stroke[i]), 1e-5f);
      HS_EXPECT_NEAR(actual_nested[i], std::max({fill[i], stroke[i], other[i]}),
                     1e-5f);
      if (fill[i] > 0.0f && fill[i] < 1.0f && stroke[i] > 0.0f)
        ++overlap;
    }
    HS_EXPECT_GT(overlap, 0);
  }
}

/** @brief Mixed angular repeats preserve each folded leaf's coverage. */
inline void test_csg_mixed_repeat() {
  constexpr int W = 96, H = 48;
  for (const auto &center : {math::X_AXIS, MIXED_CSG_CENTERS[0]}) {
    const MixedCsgFixture f(center);
    const SDF::Union u(f.fill, f.stroke);
    const auto actual = scan_coverage<W, H>(SDF::AngularRepeat(u, 3));
    const auto fill = scan_coverage<W, H>(SDF::AngularRepeat(f.fill, 3));
    const auto stroke = scan_coverage<W, H>(SDF::AngularRepeat(f.stroke, 3));
    int fills = 0, strokes = 0;
    for (size_t i = 0; i < actual.size(); ++i) {
      HS_EXPECT_NEAR(actual[i], std::max(fill[i], stroke[i]), 1e-5f);
      fills += fill[i] > stroke[i];
      strokes += stroke[i] > fill[i];
    }
    HS_EXPECT_GT(fills, 0);
    HS_EXPECT_GT(strokes, 0);
  }
}

/** @brief Subtraction carves the winning leaf while retaining its coverage metric. */
inline void test_csg_mixed_subtract() {
  constexpr int W = 96, H = 48;
  const Scan::SampleCoverage<W> cover;
  for (const auto &center : MIXED_CSG_CENTERS) {
    const MixedCsgFixture f(center);
    const SDF::Union u(f.fill, f.stroke);
    const auto axis =
        (center + f.basis.u * 0.45f + f.basis.w * 0.2f).normalized();
    const SDF::PlanarPolygon cap(
        Render::Polygon(math::make_basis(math::Quaternion(), axis), 0.25f, 8));
    const auto actual = scan_coverage<W, H>(SDF::Subtract(u, cap));
    int fills = 0, strokes = 0;
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x) {
        const math::Vector p = math::pixel_to_vector<W, H>(x, y);
        const auto a = SDF::distance_of(f.fill, p),
                   b = SDF::distance_of(f.stroke, p);
        const float fill = cover(a, true), stroke = cover(b, false);
        const bool solid = fill > stroke || (fill == stroke && a.dist < b.dist);
        auto winner = solid ? a : b;
        const float carve = -SDF::distance_of(cap, p).dist;
        if (carve > winner.dist && std::max(fill, stroke) > Scan::MIN_ALPHA) {
          fills += solid;
          strokes += !solid;
        }
        winner.dist = std::max(winner.dist, carve);
        const float expected = cover(winner, solid);
        HS_EXPECT_NEAR(actual[y * W + x],
                       expected > Scan::MIN_ALPHA ? expected : 0.0f, 1e-4f);
      }
    HS_EXPECT_GT(fills, 0);
    HS_EXPECT_GT(strokes, 0);
  }
}

/**
 * @brief Verifies a mixed-solidity intersection draws each pixel at the
 *        smaller of its children's separately drawn coverages.
 */
inline void test_csg_mixed_intersection_matches_min_composite() {
  constexpr int W = 96, H = 48;
  for (int c = 0; c < 2; ++c) {
    HS_CONTEXT("center", c);
    const MixedCsgFixture f(MIXED_CSG_CENTERS[c]);
    const SDF::Intersection<SDF::Line, SDF::PlanarPolygon> x(f.stroke, f.fill);
    const auto fill = scan_coverage<W, H>(f.fill);
    const auto stroke = scan_coverage<W, H>(f.stroke);
    const auto actual = scan_coverage<W, H>(x);
    int clipped = 0, kept = 0;
    for (size_t i = 0; i < fill.size(); ++i) {
      HS_EXPECT_NEAR(actual[i], std::min(fill[i], stroke[i]), 1e-5f);
      clipped += stroke[i] > 0.0f && fill[i] == 0.0f;
      kept += stroke[i] > 0.0f && fill[i] == 1.0f;
    }
    HS_EXPECT_GT(clipped, 0);
    HS_EXPECT_GT(kept, 0);
  }
}

/**
 * @brief Verifies a mixed-solidity smooth union draws each pixel at the larger
 *        coverage of its children's reports lowered by the smooth-minimum
 *        term, each through its own AA path.
 */
inline void test_csg_mixed_smooth_union_matches_welded_reports() {
  constexpr int W = 96, H = 48;
  constexpr float K = 0.08f;
  const Scan::SampleCoverage<W> cover;
  for (int c = 0; c < 2; ++c) {
    HS_CONTEXT("center", c);
    const MixedCsgFixture f(MIXED_CSG_CENTERS[c]);
    const SDF::SmoothUnion<SDF::PlanarPolygon, SDF::Line> su(f.fill, f.stroke,
                                                             K);
    const SDF::Union<SDF::PlanarPolygon, SDF::Line> u(f.fill, f.stroke);
    const auto actual = scan_coverage<W, H>(su);
    const auto hard = scan_coverage<W, H>(u);
    int welded = 0;
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x) {
        const math::Vector p = math::pixel_to_vector<W, H>(x, y);
        SDF::DistanceResult a = SDF::distance_of(f.fill, p);
        SDF::DistanceResult b = SDF::distance_of(f.stroke, p);
        const float h = fmaxf(K - fabsf(a.dist - b.dist), 0.0f) / K;
        const float m = h * h * h * K / 6.0f;
        a.dist -= m;
        b.dist -= m;
        float want = std::max(cover(a, true), cover(b, false));
        if (want <= Scan::MIN_ALPHA)
          want = 0.0f;
        const size_t i = static_cast<size_t>(y * W + x);
        HS_EXPECT_NEAR(actual[i], want, 1e-4f);
        HS_EXPECT_GE(actual[i], hard[i] - 1e-5f);
        welded += actual[i] > hard[i] + 0.05f;
      }
    HS_EXPECT_GT(welded, 0);
  }
}

/**
 * @brief Verifies CSG trees emitting more spans per row than the default scan
 *        capacity draw each pixel at their leaves' separately drawn composite.
 */
inline void test_csg_wide_union_matches_leaf_composite() {
  constexpr int W = 288, H = 144;
  constexpr int RINGS = 40;
  using U2 = SDF::Union<SDF::Ring, SDF::Ring>;
  using U4 = SDF::Union<U2, U2>;
  using U8 = SDF::Union<U4, U4>;
  using U16 = SDF::Union<U8, U8>;
  using U32 = SDF::Union<U16, U16>;
  using Wide = SDF::Union<U32, U8>;
  static_assert(SDF::sdf_max_spans<Wide>::value == 2 * RINGS);
  static_assert(SDF::sdf_max_spans<Wide>::value > Scan::TOP_SPAN_CAP);
  static_assert(SDF::sdf_max_spans<Wide>::value > 2 * SDF::INTERVAL_SPAN_CAP);

  // Coaxial rings about +X cross each row near the equator in two spans each.
  const math::Basis basis{math::Vector(0, 1, 0), math::Vector(1, 0, 0),
                          math::Vector(0, 0, 1)};
  std::vector<SDF::Ring> rings;
  rings.reserve(RINGS);
  for (int i = 0; i < RINGS; ++i)
    rings.emplace_back(
        Render::Ring(basis, 0.05f + 0.047f * static_cast<float>(i)), 0.02f);
  std::vector<U2> u2;
  u2.reserve(RINGS / 2);
  for (int i = 0; i < RINGS / 2; ++i)
    u2.emplace_back(rings[2 * i], rings[2 * i + 1]);
  std::vector<U4> u4;
  u4.reserve(RINGS / 4);
  for (int i = 0; i < RINGS / 4; ++i)
    u4.emplace_back(u2[2 * i], u2[2 * i + 1]);
  std::vector<U8> u8;
  u8.reserve(RINGS / 8);
  for (int i = 0; i < RINGS / 8; ++i)
    u8.emplace_back(u4[2 * i], u4[2 * i + 1]);
  const U16 u16a(u8[0], u8[1]), u16b(u8[2], u8[3]);
  const U32 u32(u16a, u16b);
  const Wide wide(u32, u8[4]);

  std::vector<float> composite(W * H, 0.0f);
  for (const SDF::Ring &ring : rings) {
    const auto alone = scan_coverage<W, H>(ring);
    for (size_t i = 0; i < composite.size(); ++i)
      composite[i] = std::max(composite[i], alone[i]);
  }
  const auto actual = scan_coverage<W, H>(wide);
  for (size_t i = 0; i < composite.size(); ++i)
    HS_EXPECT_NEAR(actual[i], composite[i], 1e-5f);

  int row_runs = 0;
  for (int x = 1; x < W; ++x)
    row_runs += composite[(H / 2) * W + x] > 0.0f &&
                composite[(H / 2) * W + x - 1] == 0.0f;
  HS_EXPECT_GT(row_runs, static_cast<int>(SDF::INTERVAL_SPAN_CAP));

  // An Intersection child as wide as the union, clipped by a filled cap.
  const math::Basis cap_basis = math::make_basis(
      math::Quaternion(), math::Vector(1, 0, 0.6f).normalized());
  const SDF::PlanarPolygon cap(Render::Polygon(cap_basis, 0.7f, 8));
  const SDF::Intersection<Wide, SDF::PlanarPolygon> clipped(wide, cap);
  const auto fill = scan_coverage<W, H>(cap);
  const auto actual_clipped = scan_coverage<W, H>(clipped);
  int kept = 0;
  for (size_t i = 0; i < composite.size(); ++i) {
    HS_EXPECT_NEAR(actual_clipped[i], std::min(composite[i], fill[i]), 1e-5f);
    kept += actual_clipped[i] > 0.0f;
  }
  HS_EXPECT_GT(kept, 0);
}

/**
 * @brief Verifies the stroke anti-aliasing alpha is a monotone ramp.
 * @details The alpha falls from ~1 at the ring centerline to 0 at its outer
 * surface through intermediate values, sampled radially outward across the
 * band.
 */
inline void test_stroke_aa_is_monotone_ramp() {
  constexpr int W = 288, H = 144;
  hs_test::StubEffect fx(W, H);
  Canvas c(fx);

  const float RADIUS = 0.5f;     // centerline at polar PI/4
  const float THICKNESS = 0.10f; // band half-width in radians
  const float TARGET = RADIUS * (math::PI_F / 2.0f);
  math::Basis basis = math::make_basis(math::Quaternion(), math::Y_AXIS);
  SDF::Ring ring(Render::Ring(basis, RADIUS), THICKNESS);

  // March outward from the centerline along the az=0 meridian.
  const int N = 12;
  float prev = 1.0f;
  bool saw_one = false, saw_zero = false, saw_mid = false;
  for (int i = 0; i < N; ++i) {
    float delta = (THICKNESS * 1.4f) * i / (N - 1); // 0 .. 1.4*thickness
    float ph = TARGET + delta;
    math::Vector p(sinf(ph), cosf(ph), 0.0f); // az=0, polar angle ph
    int count = 0;
    float a = scan_alpha_at<W, H>(ring, p, c, &count);
    if (count == 0)
      a = 0.0f; // outside the stroke -> not drawn -> alpha 0

    HS_EXPECT_LE(a, prev + 1e-4f); // monotone non-increasing outward
    prev = a;

    if (a > 0.95f)
      saw_one = true;
    if (a < 0.05f)
      saw_zero = true;
    if (a > 0.1f && a < 0.9f)
      saw_mid = true;
  }

  // Centerline ~opaque, far edge ~transparent, with a genuine ramp between.
  HS_EXPECT_TRUE(saw_one);
  HS_EXPECT_TRUE(saw_zero);
  HS_EXPECT_TRUE(saw_mid);
}

} // namespace hs_test::scan_tests
