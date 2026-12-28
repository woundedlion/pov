/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Conservative column spans and clip gates for spherical arcs.
 */

#include "tests/plot_scan/fixture.h"
#include "tests/plot_scan/raster_fixture.h"
#include "tests/plot_scan/sampling_fixture.h"

namespace hs_test {
namespace plot_scan_tests {

// ============================================================================
// Column-arc clipping, raster windows, and render-band parity tests
// ============================================================================

/** @brief The bilinear oracle reaches each tap, wraps X, and rejects misses. */
inline void test_bilinear_clip_tap_oracle_companions() {
  constexpr int W = 16, H = 8;
  const auto point = math::pixel_to_vector<W, H>(7.75f, 3.25f);
  for (int dy = 0; dy <= 1; ++dy)
    for (int dx = 0; dx <= 1; ++dx) {
      const ClipRegion clip{3 + dy, 4 + dy, 7 + dx, 8 + dx, 0, W, H};
      HS_EXPECT_TRUE((taps_in_clip<W, H>(clip, point)));
    }
  const ClipRegion MISSED_X{3, 5, 9, 10, 0, W, H};
  const ClipRegion MISSED_Y{5, 6, 7, 9, 0, W, H};
  HS_EXPECT_FALSE((taps_in_clip<W, H>(MISSED_X, point)));
  HS_EXPECT_FALSE((taps_in_clip<W, H>(MISSED_Y, point)));
  const ClipRegion WRAPPED{3, 5, 0, 1, 0, W, H};
  HS_EXPECT_TRUE((
      taps_in_clip<W, H>(WRAPPED, math::pixel_to_vector<W, H>(15.75f, 3.25f))));
}

/**
 * @brief Draws a near-meridian great circle: axis y in [-0.05, 0.05], x and z
 *        in [-1, 1].
 * @param cb Receives the circle's basis.
 * @return False when the drawn axis is shorter than 0.1; @p cb is untouched.
 */
inline bool rand_near_meridian_basis(math::Basis &cb) {
  const float adx = hs::rand_f(-1, 1);
  const float ady = hs::rand_f(-0.05f, 0.05f);
  const float adz = hs::rand_f(-1, 1);
  const math::Vector ad(adx, ady, adz);
  if (ad.length() < 0.1f)
    return false;
  cb = math::make_basis(math::Quaternion(), ad.normalized());
  return true;
}

/** @brief Point at @p angle on the great circle spanned by @p cb.u, @p cb.w. */
inline math::Vector circle_point(const math::Basis &cb, float angle) {
  return (cb.u * cosf(angle) + cb.w * sinf(angle)).normalized();
}

/**
 * @brief Pins the shared cylindrical arc-overlap helper across the wrap
 *        topologies: disjoint, overlapping, seam-crossing, containment,
 *        full-width, and empty arcs.
 */
inline void test_clip_arcs_overlap() {
  constexpr int W = 96;
  // Disjoint / touching / overlapping, no wrap.
  HS_EXPECT_FALSE(ClipRegion::arcs_overlap(10, 20, 40, 20, W));
  HS_EXPECT_FALSE(ClipRegion::arcs_overlap(10, 20, 30, 10, W)); // touch at 30
  HS_EXPECT_TRUE(ClipRegion::arcs_overlap(10, 21, 30, 10, W));  // share col 30
  HS_EXPECT_TRUE(ClipRegion::arcs_overlap(10, 20, 5, 10, W));
  // One arc contains the other.
  HS_EXPECT_TRUE(ClipRegion::arcs_overlap(10, 50, 20, 5, W));
  HS_EXPECT_TRUE(ClipRegion::arcs_overlap(20, 5, 10, 50, W));
  // Seam-crossing arc [90, 96) U [0, 10).
  HS_EXPECT_TRUE(ClipRegion::arcs_overlap(90, 16, 0, 5, W));
  HS_EXPECT_TRUE(ClipRegion::arcs_overlap(90, 16, 92, 2, W));
  HS_EXPECT_FALSE(ClipRegion::arcs_overlap(90, 16, 10, 20, W));
  HS_EXPECT_TRUE(ClipRegion::arcs_overlap(0, 5, 90, 16, W)); // symmetric
  // Full-width and empty arcs.
  HS_EXPECT_TRUE(ClipRegion::arcs_overlap(0, W, 50, 1, W));
  HS_EXPECT_TRUE(ClipRegion::arcs_overlap(30, W + 5, 0, 1, W));
  HS_EXPECT_FALSE(ClipRegion::arcs_overlap(10, 0, 10, 5, W));
  HS_EXPECT_FALSE(ClipRegion::arcs_overlap(10, 5, 10, 0, W));
}

/**
 * @brief geodesic_col_span declines an arc pole within AXIS_Y_EPS of horizontal.
 */
inline void test_col_span_rejects_ill_conditioned_pole() {
  const math::Vector A(1.0f, 0.0f, 0.0f);
  const math::Vector b = math::Vector(-1.0f, 0.0002f, 0.00000001f).normalized();
  const auto span = Plot::make_geodesic_edge_span(A, b);
  HS_EXPECT_FALSE(span.antipodal);
  HS_EXPECT_LT(std::abs(span.axis.y), Plot::AXIS_Y_EPS);
  int start = 0, length = 0;
  HS_EXPECT_FALSE(Plot::geodesic_col_span<288>(A, b, span, start, length));
}

/**
 * @brief Verifies the col-span helpers conservatively cover the rendered arc's
 *        screen-column sweep and stay within the half-width sweep bound.
 */
inline void test_col_span_covers_arc() {
  constexpr int TW = 288;
  auto col_of = [](const math::Vector &v) {
    return math::vector_to_column<TW>(v.normalized());
  };
  auto contains = [](int s, int len, float c) {
    int ci = static_cast<int>(floorf(c));
    int d = ((ci - s) % TW + TW) % TW;
    return d < len;
  };

  hs::random().seed(20260714);
  int cullable = 0;  // spans narrower than half the canvas
  int near_half = 0; // sweeps close to the half-width bound
  int fallbacks = 0; // near-meridian edges that decline to bound
  int geodesic_escapes = 0, geodesic_samples = 0;
  int over_bound = 0;

  for (int trial = 0; trial < 4000; ++trial) {
    math::Vector a, b;
    if (trial % 3 == 2) {
      // Near-meridian circle: pole-grazing arcs sweep far past the endpoints.
      math::Basis cb;
      if (!rand_near_meridian_basis(cb))
        continue;
      const float a0 = hs::rand_f(0, 2 * math::PI_F);
      const float a1 = a0 + hs::rand_f(0.5f, 3.0f);
      a = circle_point(cb, a0);
      b = circle_point(cb, a1);
    } else {
      a = rand_unit();
      b = rand_unit();
    }
    float ang = math::angle_between(a, b);
    if (ang < 0.05f)
      continue;

    int s, len;
    if (!Plot::geodesic_col_span<TW>(a, b, Plot::make_geodesic_edge_span(a, b),
                                     s, len)) {
      fallbacks++;
      continue;
    }

    math::Vector axis = Plot::make_geodesic_edge_span(a, b).axis;
    math::Vector vperp = math::cross(axis, a);
    constexpr int N = 1000;
    for (int i = 0; i <= N; ++i) {
      float t = static_cast<float>(i) / N;
      math::Vector p = sample_reference_arc(a, vperp, ang * t);
      ++geodesic_samples;
      geodesic_escapes += !contains(s, len, col_of(p));
    }

    // Rounding a fractional start and including both endpoints add two columns.
    over_bound += len > TW / 2 + 2 * Plot::COL_PAD + 2;
    if (len < TW / 2)
      cullable++;
    if (len > TW / 2 - 10)
      near_half++;
  }
  HS_EXPECT_EQ(geodesic_escapes, 0);
  HS_EXPECT_GT(geodesic_samples, 1000000);
  HS_EXPECT_EQ(over_bound, 0);
  HS_EXPECT_GT(cullable, 500);
  HS_EXPECT_GT(near_half, 50);
  HS_EXPECT_LT(fallbacks, 400);

  // Exact-antipodal edges must cover the semicircle about
  // stable_perpendicular_axis, not just the endpoint columns.
  int antipodal_escapes = 0, antipodal_samples = 0;
  for (int trial = 0; trial < 500; ++trial) {
    math::Vector a = rand_unit();
    math::Vector b = a * -1.0f;
    int s, len;
    if (!Plot::geodesic_col_span<TW>(a, b, Plot::make_geodesic_edge_span(a, b),
                                     s, len))
      continue;
    math::Vector axis = Plot::stable_perpendicular_axis(a);
    math::Vector vperp = math::cross(axis, a);
    constexpr int N = 1000;
    for (int i = 0; i <= N; ++i) {
      float t = static_cast<float>(i) / N;
      math::Vector p = sample_reference_arc(a, vperp, math::PI_F * t);
      ++antipodal_samples;
      antipodal_escapes += !contains(s, len, col_of(p));
    }
  }
  HS_EXPECT_EQ(antipodal_escapes, 0);
  HS_EXPECT_GT(antipodal_samples, 400000);

  // Planar edges: ground truth is the unprojected chart line.
  int planar_bounded = 0, planar_fallbacks = 0;
  int planar_escapes = 0, planar_samples = 0;
  for (int trial = 0; trial < 3000; ++trial) {
    math::Vector center = rand_unit();
    math::Basis basis = math::make_basis(math::Quaternion(), center);
    math::Vector a, b;
    random_disk_edge(basis, a, b);

    int s, len;
    if (!Plot::planar_col_span<TW>(
            a, basis, Plot::make_planar_edge_span(a, b, basis), s, len)) {
      planar_fallbacks++;
      continue;
    }
    planar_bounded++;

    auto p1 = Plot::azimuthal_project(a, basis);
    auto p2 = Plot::azimuthal_project(b, basis);
    constexpr int N = 1000;
    for (int i = 0; i <= N; ++i) {
      float t = static_cast<float>(i) / N;
      math::Vector p = Plot::azimuthal_unproject(
          p1.x + (p2.x - p1.x) * t, p1.y + (p2.y - p1.y) * t, basis);
      ++planar_samples;
      planar_escapes += !contains(s, len, col_of(p));
    }
  }
  HS_EXPECT_EQ(planar_escapes, 0);
  HS_EXPECT_GT(planar_samples, 1500000);
  HS_EXPECT_GT(planar_bounded, 1500);
  HS_EXPECT_GT(planar_fallbacks, 20);
}

// Hoisted raw-geometry culls require identity world stages without cull_edge.
static_assert(!Pipeline<96, 48>::has_world_cull);
static_assert(Pipeline<96, 48, Filter::World::Mobius>::has_world_cull);
static_assert(!Pipeline<96, 48, Filter::World::Hole>::has_world_cull);
static_assert(
    !Pipeline<96, 48, Filter::Screen::AntiAlias<96, 48>>::has_world_cull);
static_assert(Pipeline<96, 48, Filter::World::Orient>::has_world_cull);
static_assert(Pipeline<96, 48, Filter::World::Orient,
                       Filter::Screen::AntiAlias<96, 48>>::has_world_cull);

// has_world_stage: true for every world-space stage, including the ones that
// define no cull_edge.
static_assert(!Pipeline<96, 48>::has_world_stage);
static_assert(
    !Pipeline<96, 48, Filter::Screen::AntiAlias<96, 48>>::has_world_stage);
static_assert(!Filter::Screen::DirectAntiAliasSink<96, 48>::has_world_stage);
static_assert(Pipeline<96, 48, Filter::World::Mobius>::has_world_stage);
static_assert(Pipeline<96, 48, Filter::World::Hole,
                       Filter::Screen::AntiAlias<96, 48>>::has_world_stage);
static_assert(Pipeline<96, 48, Filter::World::Orient>::has_world_stage);
static_assert(!Pipeline<96, 48, Filter::World::Hole,
                        Filter::Screen::AntiAlias<96, 48>>::table_world_stages);
static_assert(Pipeline<96, 48, Filter::World::Orient,
                       Filter::Screen::AntiAlias<96, 48>>::table_world_stages);

/**
 * @brief Verifies edge_visible_in_clip never culls an edge whose densely
 *        sampled arc lands an anti-alias tap in the clip, and still culls.
 */
inline void test_edge_visible_in_clip_is_conservative() {
  constexpr int TW = 288, TH = 144;
  Pipeline<TW, TH> sink;

  {
    const ClipRegion clip{72, 73, 0, TW, 0, TW, TH};
    const auto a = math::pixel_to_vector<TW, TH>(110.25f, 70.982f);
    const auto b = math::pixel_to_vector<TW, TH>(110.25f, 71.018f);
    const auto xc = clip.x_clip();
    HS_CONTEXT("second endpoint only");
    HS_EXPECT_FALSE(Plot::make_geodesic_edge_span(a, b).have_axis);
    HS_EXPECT_FALSE((taps_in_clip<TW, TH>(clip, a)));
    HS_EXPECT_TRUE((taps_in_clip<TW, TH>(clip, b)));
    HS_EXPECT_FALSE(
        (Plot::edge_visible_in_clip<TW, TH>(sink, clip, xc, a, a, nullptr)));
    HS_EXPECT_TRUE(
        (Plot::edge_visible_in_clip<TW, TH>(sink, clip, xc, a, b, nullptr)));
  }

  hs::random().seed(20260716);
  const int bands[][4] = {
      {0, 72, 0, 144},     // segment quadrant; margin wraps rs past the seam
      {36, 108, 144, 288}, // opposite half; also seam-wrapping via margin
      {0, 144, 60, 200},   // interior wedge, non-wrapping
      {100, 144, 0, 288},  // full-width x: XClip inactive, y-only cull
      {0, 144, 0, 288},    // full canvas
  };
  int visible = 0, culled = 0;
  for (const auto &bd : bands) {
    const ClipRegion cr{bd[0], bd[1], bd[2], bd[3], 1, TW, TH};
    const auto xc = cr.x_clip();
    constexpr int SAMPLES = 512;

    for (int trial = 0; trial < 2000; ++trial) {
      math::Vector a = rand_unit();
      math::Vector b;
      switch (trial % 7) {
      case 0:
        b = a * -1.0f; // antipodal
        break;
      case 1: // near-collapsed
        b = (a + math::Vector(1e-4f, 0.0f, 0.0f)).normalized();
        break;
      case 2: { // near-meridian arc (pole-grazing, axis.y ~ 0)
        math::Basis cb;
        if (!rand_near_meridian_basis(cb)) {
          b = rand_unit();
          break;
        }
        const float a0 = hs::rand_f(0, 2 * math::PI_F);
        a = circle_point(cb, a0);
        b = circle_point(cb, a0 + 1.5f);
        break;
      }
      default:
        b = rand_unit();
      }

      const bool got =
          Plot::edge_visible_in_clip<TW, TH>(sink, cr, xc, a, b, nullptr);
      const Plot::GeodesicEdgeSpan es = Plot::make_geodesic_edge_span(a, b);
      bool reached = taps_in_clip<TW, TH>(cr, a);
      if (es.have_axis) {
        const math::Vector tangent = math::cross(es.axis, a);
        for (int k = 1; k <= SAMPLES && !reached; ++k) {
          const float angle = es.total * (static_cast<float>(k) / SAMPLES);
          reached =
              taps_in_clip<TW, TH>(cr, sample_reference_arc(a, tangent, angle));
        }
      } else {
        reached = reached || taps_in_clip<TW, TH>(cr, b);
      }
      HS_EXPECT_TRUE(got || !reached);
      (got ? visible : culled)++;
    }

    for (int trial = 0; trial < 2000; ++trial) {
      math::Vector center = rand_unit();
      math::Basis basis = math::make_basis(math::Quaternion(), center);
      math::Vector a, b;
      random_disk_edge(basis, a, b);

      const bool got =
          Plot::edge_visible_in_clip<TW, TH>(sink, cr, xc, a, b, &basis);
      const Plot::PlanarEdgeSpan ps = Plot::make_planar_edge_span(a, b, basis);
      bool reached = false;
      for (int k = 0; k <= SAMPLES && !reached; ++k) {
        const float t = static_cast<float>(k) / SAMPLES;
        reached = taps_in_clip<TW, TH>(
            cr, Plot::azimuthal_unproject(ps.p1.x + ps.dx * t,
                                          ps.p1.y + ps.dy * t, basis));
      }
      HS_EXPECT_TRUE(got || !reached);
      (got ? visible : culled)++;
    }
  }
  HS_EXPECT_GT(visible, 2000);
  HS_EXPECT_GT(culled, 2000);
}

/** @brief Clipped wireframes match full renders with and without vertex displacement. */
inline void test_mesh_edge_gate_pixel_parity() {
  constexpr int W = 96, H = 48;
  configure_arenas_default();

  IcosahedronEdges ico;
  const MeshState &mesh = ico.mesh;
  const ArenaVector<Plot::Mesh::Edge> &edges = ico.edges;

  auto shade = white_shader(0.9f);

  hs::random().seed(0x5EED);
  constexpr auto CLIPS = quadrant_wedge_clips<W, H>();
  RenderBandDiff totals[2];

  MeshState posed;
  posed.vertices.bind(ico.geom, mesh.vertices.size());
  for (size_t i = 0; i < mesh.vertices.size(); ++i)
    posed.vertices.push_back(mesh.vertices[i]);

  for (int trial = 0; trial < 12; ++trial) {
    math::Vector axis = rand_cube_vector();
    if (axis.length() < 0.1f)
      axis = math::Y_AXIS;
    math::Quaternion q =
        math::make_rotation(axis.normalized(), hs::rand_f(0, 2 * math::PI_F));
    for (size_t i = 0; i < mesh.vertices.size(); ++i)
      posed.vertices[i] = math::rotate(mesh.vertices[i], q);

    auto rotate = [&](Fragment &f) { f.pos = math::rotate(f.pos, q); };
    for (bool displace : {false, true}) {
      auto render = [&](hs_test::StubEffect &fx) {
        Pipeline<W, H, Filter::Screen::AntiAlias<W, H>> filters{
            Filter::Screen::AntiAlias<W, H>()};
        Canvas c(fx);
        if (displace)
          Plot::Mesh::draw<W, H>(filters, c, mesh, edges, shade, rotate);
        else
          Plot::Mesh::draw<W, H>(filters, c, posed, edges, shade);
      };
      const auto diff = expect_clip_band_parity<W, H>(
          displace ? "displaced mesh edge gate" : "mesh edge gate", render,
          CLIPS);
      totals[displace].lit += diff.lit;
      totals[displace].margin_lit += diff.margin_lit;
    }
  }
  for (const auto &total : totals) {
    HS_EXPECT_GT(total.lit, 200);
    HS_EXPECT_GT(total.margin_lit, 20);
  }
}

/** @brief Short geodesic spans report their true, monotone arc length. */
inline void test_short_geodesic_arc_lengths() {
  float previous = 0.0f;
  for (float angle : {0.0001f, 0.0002f, 0.00025f, 0.0004f, 0.0005f}) {
    const math::Vector A(1.0f, 0.0f, 0.0f);
    const math::Vector b(cosf(angle), 0.0f, sinf(angle));
    const auto span = Plot::make_geodesic_edge_span(A, b);
    HS_EXPECT_NEAR(span.total, angle, 1e-9f);
    HS_EXPECT_GT(span.total, previous);
    previous = span.total;
  }
}

/** @brief Endpoint shortcuts obey the same arc window as the adaptive walk. */
inline void test_rasterize_short_edge_windows() {
  constexpr int W = 96, H = 48;
  const math::Basis basis =
      math::make_basis(math::Quaternion(), math::Vector(1, 0, 0));
  for (bool planar : {false, true}) {
    for (float distance : {0.0f, 0.0001f, 0.02f}) {
      ScratchScope scope(plot_arena());
      Fragments points;
      const math::Vector ends[] = {
          math::Vector(1, 0, 0),
          math::Vector(cosf(distance), 0, sinf(distance))};
      bind_trail(points, ends);
      hs_test::StubEffect fx(W, H);
      Canvas canvas(fx);
      CapturePipeline sink;
      int shaded = 0;
      auto shader = [&](const math::Vector &, Fragment &) { ++shaded; };
      Plot::RasterOptions options;
      if (planar)
        options.projection = Plot::RasterProjection::planar(basis);
      options.plot_t_start = 0.25f;
      options.plot_t_end = 0.75f;
      Plot::rasterize<W, H>(sink, canvas, points, shader, options);
      HS_EXPECT_EQ(shaded, 0);
      HS_EXPECT_TRUE(sink.plotted.empty());
      options.plot_t_start = 0;
      options.plot_t_end = 1;
      Plot::rasterize<W, H>(sink, canvas, points, shader, options);
      HS_EXPECT_GT(shaded, 0);
      HS_EXPECT_FALSE(sink.plotted.empty());
    }
  }
}

/** @brief An open upper window retains the whole edge's terminal sample. */
inline void test_rasterize_window_preserves_terminal_sample() {
  constexpr int W = 96, H = 48;
  const std::pair<math::Vector, math::Vector> EDGES[] = {
      {math::Vector(-0x1.6a5c08p-1f, -0x1.38938ap-2f, 0x1.463602p-1f),
       math::Vector(0x1.d7291p-6f, 0x1.835d7cp-2f, 0x1.d9b94cp-1f)},
      {math::Vector(-0x1.55a9acp-2f, 0x1.84c37cp-1f, -0x1.1e0c5p-1f),
       math::Vector(-0x1.8aa97ep-1f, 0x1.f1a1bap-2f, -0x1.a5ca0ep-2f)},
  };
  for (const auto &[start, end] : EDGES) {
    ScratchScope sc(plot_arena());
    Fragments points;
    points.bind(plot_arena(), 2);
    Fragment a, b;
    a.pos = start;
    b.pos = end;
    a.v0 = 0.0f;
    b.v0 = 1.0f;
    points.push_back(a);
    points.push_back(b);

    auto check = [&]<bool SinglePass>() {
      hs_test::StubEffect fx(W, H);
      Canvas canvas(fx);
      CapturePipeline full, clipped;
      float terminal_t = 0.0f;
      auto shade = [&](const math::Vector &, Fragment &f) {
        terminal_t = f.v0;
      };
      Plot::rasterize<W, H, Plot::RasterConfig{.single_pass = SinglePass}>(
          full, canvas, points, shade);
      const float full_terminal_t = terminal_t;
      Plot::rasterize<W, H, Plot::RasterConfig{.single_pass = SinglePass}>(
          clipped, canvas, points, shade, {.plot_t_start = 0.5f});
      HS_EXPECT_GT(clipped.plotted.size(), size_t{2});
      if (clipped.plotted.size() <= 2 || full.plotted.empty())
        return;
      HS_EXPECT_LT(clipped.plotted.size(), full.plotted.size());
      HS_EXPECT_EQ(terminal_t, full_terminal_t);
      HS_EXPECT_VEC(clipped.plotted.back(), full.plotted.back(), 0.0f);
      CapturePipeline bounded;
      Plot::rasterize<W, H, Plot::RasterConfig{.single_pass = SinglePass}>(
          bounded, canvas, points, shade,
          {.plot_t_start = 0.5f, .plot_t_end = 0.75f});
      HS_EXPECT_GT(bounded.plotted.size(), size_t{1});
      HS_EXPECT_LT(bounded.plotted.size(), clipped.plotted.size());
      HS_EXPECT_LE(terminal_t, 0.75f);
      CapturePipeline near_end;
      terminal_t = -1.f;
      const float before_end = std::nextafter(1.0f, 0.0f);
      Plot::rasterize<W, H, Plot::RasterConfig{.single_pass = SinglePass}>(
          near_end, canvas, points, shade, {.plot_t_end = before_end});
      HS_EXPECT_GT(near_end.plotted.size(), size_t{1});
      HS_EXPECT_GT(terminal_t, .75f);
      HS_EXPECT_LE(terminal_t, before_end);
    };
    check.template operator()<false>();
    check.template operator()<true>();
  }
}

/**
 * @brief End-to-end conservativeness of the rasterizer's column cull: a
 *        quadrant/wedge-clipped render is pixel-identical to the full render
 *        inside the render band, including its margin ring.
 */
inline void test_rasterize_column_cull_pixel_parity() {
  constexpr int W = 96, H = 48;
  auto shade = white_shader(0.9f);

  hs::random().seed(0xC01C);
  constexpr auto CLIPS = quadrant_wedge_clips<W, H>();
  int lit_total = 0, margin_lit_total = 0, row_margin_lit_total = 0;

  for (int trial = 0; trial < 50; ++trial) {
    const bool planar = (trial & 1);
    constexpr size_t WALK = 6;
    math::Vector walk[WALK];
    math::Basis chart;

    if (planar) {
      chart = math::make_basis(math::Quaternion(), rand_unit());
      float radius = hs::rand_f(0.3f, 1.3f);
      float a0 = hs::rand_f(0, 2 * math::PI_F);
      for (size_t i = 0; i < WALK; ++i) {
        float ang = a0 + hs::rand_f(0.2f, 1.0f) * static_cast<float>(i);
        walk[i] = disk_point(chart, radius, ang);
      }
    } else {
      walk[0] = rand_unit();
      for (size_t i = 1; i < WALK; ++i) {
        walk[i] = random_hop(walk[i - 1], 0.15f, 0.7f);
      }
    }

    auto render = [&](hs_test::StubEffect &fx) {
      Pipeline<W, H, Filter::Screen::AntiAlias<W, H>> filters{
          Filter::Screen::AntiAlias<W, H>()};
      ScratchScope sc(plot_arena());
      Fragments pts;
      bind_trail(pts, walk);
      Canvas c(fx);
      Plot::rasterize<W, H>(
          filters, c, pts, shade,
          {.projection = planar ? Plot::RasterProjection::planar(chart)
                                : Plot::RasterProjection{}});
    };

    const RenderBandDiff total =
        expect_clip_band_parity<W, H>("raster column cull", render, CLIPS);
    lit_total += total.lit;
    margin_lit_total += total.margin_lit;
    row_margin_lit_total += total.row_margin_lit;
  }
  HS_EXPECT_GT(lit_total, 200);
  HS_EXPECT_GT(margin_lit_total, 20);
  HS_EXPECT_GT(row_margin_lit_total, 0);
}

/**
 * @brief Pins the whole-trail column cull to the per-edge column bound.
 * @details An edge with no bounded azimuth span must not be culled from its
 *          endpoint columns.
 */
inline void test_gate_trail_column_cull_honors_unbounded_edge() {
  constexpr int TW = 288, TH = 144;
  Pipeline<TW, TH, Filter::Screen::AntiAlias<TW, TH>> pipeline{
      Filter::Screen::AntiAlias<TW, TH>()};
  const math::Vector START(-0.616987944f, -0.142148912f, 0.774028182f);
  const math::Vector END(-0.623163402f, 0.021294117f, 0.78180176f);

  HS_EXPECT_FALSE(Plot::make_geodesic_edge_span(START, END).azimuth_bounded);
  size_t excluding_bands = 0;
  ScratchScope sc(plot_arena());
  Fragments trail;
  const math::Vector ENDS[] = {START, END};
  bind_trail(trail, ENDS);

  for (int x0 = 0; x0 < TW; x0 += 24) {
    const ClipRegion cr{0, TH, x0, std::min(x0 + 96, TW), 1, TW, TH};
    const auto xc = cr.x_clip();

    const auto start_px = math::vector_to_pixel<TW, TH>(START);
    const auto end_px = math::vector_to_pixel<TW, TH>(END);
    excluding_bands += !cr.contains_x(static_cast<int>(start_px.x)) &&
                       !cr.contains_x(static_cast<int>(end_px.x));
    uint8_t bits[2];
    const bool any =
        Plot::gate_trail_edges<TW, TH>(pipeline, cr, xc, trail, bits);
    const bool want = Plot::edge_visible_in_clip<TW, TH>(pipeline, cr, xc,
                                                         START, END, nullptr);
    HS_EXPECT_EQ(any, want);
    HS_EXPECT_EQ(bits[0] != 0, want);
  }
  HS_EXPECT_GT(excluding_bands, size_t{0});
}

/** @brief Neither geodesic gate culls raster taps across the seam near a pole. */
inline void test_geodesic_gates_keep_polar_taps() {
  constexpr int W = 288, H = 144;
  hs_test::StubEffect fx(W, H);
  Canvas canvas(fx);
  DirectCapturePipeline pipeline;
  constexpr ClipRegion CLIPS[] = {{0, H, W - 16, W - 2, 0, W, H},
                                  {H / 3, 2 * H / 3, 0, 2, 0, W, H}};
  for (float pole : {-1.0f, 1.0f}) {
    int hits = 0, rejects = 0;
    for (float radius : {0.005f, 0.012f, 0.02f, 0.06f}) {
      const math::Vector b(radius, pole * sqrtf(1.0f - radius * radius), 0.0f);
      const math::Vector tangent =
          (math::Z_AXIS + math::cross(math::Z_AXIS, b) * 0.2f).normalized();
      for (int i = 8; i <= 32; ++i) {
        const auto a = sample_reference_arc(b, tangent, i * 0.01f);
        ScratchScope scope(plot_arena());
        Fragments points;
        const math::Vector ends[] = {a, b};
        bind_trail(points, ends);
        pipeline.plotted.clear();
        Plot::rasterize<W, H, Plot::RasterConfig{.single_pass = true}>(
            pipeline, canvas, points, noop_shader);
        const auto span = Plot::make_geodesic_edge_span(a, b);
        for (const auto &clip : CLIPS) {
          HS_CONTEXT(pole > 0.0f ? "north" : "south", i, clip.x_start);
          const auto xc = clip.x_clip();
          const bool exact =
              Plot::exact_geodesic_edge_visible<W, H>(clip, xc, a, b, span);
          const auto raw = Plot::raw_geodesic_edge_gate<W, H>(
              clip, xc, Plot::y_to_screen_row<H>(a.y),
              Plot::y_to_screen_row<H>(b.y), math::vector_to_column<W>(a),
              math::vector_to_column<W>(b), a, b);
          const bool reached = std::any_of(
              pipeline.plotted.begin(), pipeline.plotted.end(),
              [&](const auto &p) { return taps_in_clip<W, H>(clip, p); });
          hits += reached;
          rejects += !exact;
          HS_EXPECT_TRUE(!reached || exact);
          HS_EXPECT_TRUE(!reached ||
                         raw != Plot::RawGeodesicGateResult::CULLED);
        }
      }
    }
    if (math::DisplayGeometry<H>::HAS_NORTH_POLE &&
        math::DisplayGeometry<H>::HAS_SOUTH_POLE)
      HS_EXPECT_GT(hits, 0);
    HS_EXPECT_GT(rejects, 0);
  }
}

/**
 * @brief Compares the raw-cross long-edge gate with the normalized span gate.
 */
inline void test_raw_geodesic_edge_gate_parity() {
  constexpr int W = 288, H = 144;
  auto exact_gate = [](const ClipRegion &cr, const ClipRegion::XClip &xc,
                       float ra, float rb, float ca, float cb,
                       const math::Vector &a, const math::Vector &b) {
    const Plot::GeodesicEdgeSpan es = Plot::make_geodesic_edge_span(a, b);
    return Plot::exact_geodesic_edge_visible<W, H>(
        cr, xc, ra, rb, a, b, es, [&](int &s, int &l) {
          return Plot::geodesic_col_span_cols<W>(ca, cb, a, es, s, l);
        });
  };
  auto run = [&](const ClipRegion &cr, const math::Vector &a,
                 const math::Vector &b) {
    const auto xc = cr.x_clip();
    const float ra = Plot::y_to_screen_row<H>(a.y);
    const float rb = Plot::y_to_screen_row<H>(b.y);
    const float ca = math::vector_to_column<W>(a);
    const float cb = math::vector_to_column<W>(b);
    const bool exact = exact_gate(cr, xc, ra, rb, ca, cb, a, b);
    const auto raw =
        Plot::raw_geodesic_edge_gate<W, H>(cr, xc, ra, rb, ca, cb, a, b);
    if (raw != Plot::RawGeodesicGateResult::EXACT_FALLBACK)
      HS_EXPECT_EQ(raw == Plot::RawGeodesicGateResult::VISIBLE, exact);
    return raw;
  };

  ClipRegion cr{0, H / 2, 0, W / 2, 1, W, H};

  const math::Vector A = math::X_AXIS;
  auto arc = [&](float angle, const math::Vector &tangent) {
    return (A * cosf(angle) + tangent * sinf(angle)).normalized();
  };
  HS_EXPECT_EQ(run(cr, A, arc(0.0005f, math::Z_AXIS)),
               Plot::RawGeodesicGateResult::EXACT_FALLBACK);
  HS_EXPECT_EQ(run(cr, A, arc(math::PI_F - 0.0005f, math::Z_AXIS)),
               Plot::RawGeodesicGateResult::EXACT_FALLBACK);
  HS_EXPECT_EQ(run(cr, A, arc(0.4f, math::Y_AXIS)),
               Plot::RawGeodesicGateResult::EXACT_FALLBACK);

  hs::random().seed(0xC2055);
  const int CLIPS[][4] = {
      {0, H / 2, 0, W / 2}, {0, H / 2, W / 2, W}, {H / 2, H, 0, W / 2},
      {H / 2, H, W / 2, W}, {24, 120, 250, W},    {0, H, 40, 112},
  };
  int raw_count = 0;
  for (const auto &bounds : CLIPS) {
    cr = ClipRegion{bounds[0], bounds[1], bounds[2], bounds[3], 1, W, H};
    for (int trial = 0; trial < 5000; ++trial) {
      const math::Vector p = rand_unit();
      math::Vector tangent;
      do {
        const math::Vector r = rand_cube_vector();
        tangent = r - p * math::dot(r, p);
      } while (tangent.length() < 0.05f);
      tangent = tangent.normalized();
      const float angle = hs::rand_f(0.03f, math::PI_F - 0.03f);
      const math::Vector q =
          (p * cosf(angle) + tangent * sinf(angle)).normalized();
      const auto result = run(cr, p, q);
      if (result != Plot::RawGeodesicGateResult::EXACT_FALLBACK)
        ++raw_count;
    }

    for (int pole = 0; pole < 200; ++pole) {
      const float epsilon = hs::rand_f(1.0e-4f, 0.05f);
      const float azimuth = hs::rand_f(0.0f, 2.0f * math::PI_F);
      const float sp = sinf(epsilon);
      const math::Vector p(sp * cosf(azimuth),
                           (pole & 1) ? cosf(epsilon) : -cosf(epsilon),
                           sp * sinf(azimuth));
      math::Vector tangent = math::cross(p, math::Y_AXIS);
      if (tangent.length() < 1.0e-4f)
        tangent = math::cross(p, math::X_AXIS);
      tangent = tangent.normalized();
      const math::Vector q =
          (p * cosf(0.08f) + tangent * sinf(0.08f)).normalized();
      const auto result = run(cr, p, q);
      if (result != Plot::RawGeodesicGateResult::EXACT_FALLBACK)
        ++raw_count;
    }

    const float GUARDED_ANGLES[] = {1.0e-6f, 5.0e-4f, 1.5e-3f, 2.5e-3f};
    for (float angle : GUARDED_ANGLES) {
      for (float end_angle : {angle, math::PI_F - angle}) {
        const auto result = run(cr, A, arc(end_angle, math::Z_AXIS));
        if (result != Plot::RawGeodesicGateResult::EXACT_FALLBACK)
          ++raw_count;
      }
    }
  }
  HS_EXPECT_GT(raw_count, 25000);
}

/**
 * @brief Pins the raw gate's bounded column normalization to the shared span.
 */
inline void test_finish_col_span_one_period() {
  constexpr int W = 288;
  for (int s = 0; s < 4 * W; ++s) {
    const float start = static_cast<float>(s) * 0.25f;
    for (int l = 0; l <= W; l += 3) {
      for (float length :
           {static_cast<float>(l), static_cast<float>(l) + 0.125f}) {
        int raw_s, raw_len, exact_s, exact_len;
        Plot::finish_col_span_one_period<W>(start, length, raw_s, raw_len);
        Plot::finish_col_span<W>(start, length, exact_s, exact_len);
        HS_EXPECT_GE(raw_s, 0);
        HS_EXPECT_LT(raw_s, W);
        HS_EXPECT_EQ(raw_s, exact_s);
        HS_EXPECT_EQ(raw_len, exact_len);
      }
    }
  }
}

/**
 * @brief The conditional-add column wrap is bit-exact with wrap() over (-W, W).
 */
inline void test_wrap_one_period_matches_modulo() {
  constexpr int W = 288;
  constexpr float FW = static_cast<float>(W);
  int divergent = 0;
  int probed = 0;
  float first_bad = 2.0f * FW; // outside the domain, so no probe can match it
  auto check = [&](float d) {
    ++probed;
    const float fast = Plot::wrap_one_period<W>(d);
    const float exact = math::wrap(d, FW);
    if (std::bit_cast<uint32_t>(fast) != std::bit_cast<uint32_t>(exact)) {
      if (divergent == 0)
        first_bad = d;
      ++divergent;
    }
  };

  // Differences of two [0, W) column positions.
  for (int i = 0; i < 4 * W; ++i) {
    const float a = static_cast<float>(i) * 0.25f;
    for (int j = 0; j < 4 * W; j += 7)
      check(static_cast<float>(j) * 0.25f - a);
  }

  // The seam: magnitudes where d + W rounds up to exactly W, plus both zeros
  // and the extremes of the domain.
  check(0.0f);
  check(-0.0f);
  for (uint32_t bits = 1; bits <= (1u << 20); bits <<= 1) {
    const float tiny = std::bit_cast<float>(bits);
    check(tiny);
    check(-tiny);
  }
  const float top = std::bit_cast<float>(std::bit_cast<uint32_t>(FW) - 1u);
  for (uint32_t back = 0; back < 64; ++back) {
    const float d = std::bit_cast<float>(std::bit_cast<uint32_t>(top) - back);
    check(d);
    check(-d);
  }

  HS_EXPECT_EQ(divergent, 0);
  HS_EXPECT_EQ(first_bad, 2.0f * FW);
  HS_EXPECT_GT(probed, 100000);
}

/**
 * @brief Exercises the Cartesian quadrant gate's rejecting and fallback cases.
 */
inline void test_cartesian_quadrant_gate_classification() {
  constexpr int W = 288, H = 144;
  auto clip = [](int y0, int y1, int x0, int x1) {
    return ClipRegion{y0, y1, x0, x1, 1, W, H};
  };
  auto classify = [](const ClipRegion &cr,
                     std::initializer_list<math::Vector> points) {
    ScratchScope sc(plot_arena());
    Fragments trail;
    trail.bind(plot_arena(), points.size());
    for (const math::Vector &p : points) {
      Fragment f;
      f.pos = p.normalized();
      trail.push_back(f);
    }
    return Plot::cartesian_quadrant_trail_gate(
        Plot::make_cartesian_quadrant_clip<W, H>(cr), trail);
  };

  const ClipRegion north_left = clip(0, H / 2, 0, W / 2);
  const ClipRegion south_right = clip(H / 2, H, W / 2, W);
  HS_EXPECT_EQ(classify(north_left, {math::Vector(0.5f, -0.8f, 0.3f),
                                     math::Vector(0.51f, -0.79f, 0.31f)}),
               Plot::CartesianTrailGateResult::LATITUDE_REJECT);
  HS_EXPECT_EQ(classify(north_left, {math::Vector(0.3f, 0.5f, -0.8f),
                                     math::Vector(0.31f, 0.51f, -0.79f)}),
               Plot::CartesianTrailGateResult::MERIDIAN_REJECT);
  HS_EXPECT_EQ(classify(south_right, {math::Vector(0.5f, 0.8f, 0.3f),
                                      math::Vector(0.51f, 0.79f, 0.31f)}),
               Plot::CartesianTrailGateResult::LATITUDE_REJECT);
  HS_EXPECT_EQ(classify(south_right, {math::Vector(0.3f, -0.5f, 0.8f),
                                      math::Vector(0.31f, -0.51f, 0.79f)}),
               Plot::CartesianTrailGateResult::MERIDIAN_REJECT);

  // Poles and both quadrant boundaries remain exact-fallback cases.
  HS_EXPECT_EQ(classify(north_left, {math::Y_AXIS, math::Y_AXIS}),
               Plot::CartesianTrailGateResult::EXACT_FALLBACK);
  HS_EXPECT_EQ(classify(south_right, {-math::Y_AXIS, -math::Y_AXIS}),
               Plot::CartesianTrailGateResult::EXACT_FALLBACK);
  HS_EXPECT_EQ(classify(north_left, {math::X_AXIS, math::X_AXIS}),
               Plot::CartesianTrailGateResult::EXACT_FALLBACK);
  HS_EXPECT_EQ(classify(north_left, {math::Z_AXIS, math::Z_AXIS}),
               Plot::CartesianTrailGateResult::EXACT_FALLBACK);

  // Large and antipodal arcs retain enough slack to fall back; a tiny trail
  // well outside still takes the cheap rejection.
  HS_EXPECT_EQ(classify(north_left, {math::Vector(0.6f, -0.8f, 0.0f),
                                     math::Vector(-0.6f, -0.8f, 0.0f)}),
               Plot::CartesianTrailGateResult::EXACT_FALLBACK);
  HS_EXPECT_EQ(classify(north_left, {math::X_AXIS, -math::X_AXIS}),
               Plot::CartesianTrailGateResult::EXACT_FALLBACK);
  HS_EXPECT_EQ(classify(north_left, {math::Vector(0.0f, -1.0f, 0.001f),
                                     math::Vector(0.0f, -1.0f, 0.00101f)}),
               Plot::CartesianTrailGateResult::LATITUDE_REJECT);

  ClipRegion wedge = clip(0, H / 2, 10, 100);
  HS_EXPECT_EQ(classify(wedge, {math::Y_AXIS, math::Y_AXIS}),
               Plot::CartesianTrailGateResult::EXACT_FALLBACK);
}

/**
 * @brief A point trail the latitude gate rejects puts no tap row in the clip
 *        under the renderer's fast_acos row map.
 */
inline void test_cartesian_latitude_gate_covers_row_map_error() {
  constexpr int W = 288, H = 144;
  for (bool north : {true, false}) {
    HS_CONTEXT(north ? "north" : "south");
    const ClipRegion cr{
        north ? 0 : H / 2, north ? H / 2 : H, 0, W / 2, 1, W, H};
    const auto clip = Plot::make_cartesian_quadrant_clip<W, H>(cr);
    HS_EXPECT_TRUE(clip.active);
    const math::Vector mid = math::pixel_to_vector<W, H>(W / 4, H / 2);
    const float azimuth_norm = sqrtf(mid.x * mid.x + mid.z * mid.z);
    int rejected = 0, near_misses = 0;
    // Walk signed latitude down from the threshold, out of the clip.
    for (int step = 1; step <= 4000; ++step) {
      const float signed_y = clip.latitude_threshold - step * 5e-8f;
      const float y = clip.latitude_sign * signed_y;
      const float ring = sqrtf(1.0f - y * y) / azimuth_norm;
      ScratchScope sc(plot_arena());
      Fragments trail;
      trail.bind(plot_arena(), 2);
      Fragment f;
      f.pos = math::Vector(mid.x * ring, y, mid.z * ring);
      trail.push_back(f);
      trail.push_back(f);
      const int row =
          static_cast<int>(floorf(math::vector_to_pixel<W, H>(f.pos).y));
      const bool tap_in_clip = cr.contains_y(row) || cr.contains_y(row + 1);
      near_misses += tap_in_clip;
      if (Plot::cartesian_quadrant_trail_gate(clip, trail) ==
          Plot::CartesianTrailGateResult::LATITUDE_REJECT) {
        ++rejected;
        HS_EXPECT_FALSE(tap_in_clip);
      }
    }
    HS_EXPECT_GT(rejected, 0);
    HS_EXPECT_GT(near_misses, 0);
  }
}

/** @brief A full-row margin falls back to the exact Cartesian gate. */
inline void test_cartesian_quadrant_gate_full_row_margin_falls_back() {
  for (int north : {0, 1}) {
    const ClipRegion cr{north ? 0 : 10, north ? 10 : 20, 0, 48, 10, 96, 20};
    const auto clip = Plot::make_cartesian_quadrant_clip<96, 20>(cr);
    HS_EXPECT_TRUE(clip.active);
    HS_EXPECT_EQ(clip.latitude_threshold, -1.0f);
    ScratchScope scope(plot_arena());
    Fragments trail;
    trail.bind(plot_arena(), 2);
    for (float x : {0.0001f, 0.0002f}) {
      Fragment fragment;
      fragment.pos =
          math::Vector(x, north ? -1.0f : 1.0f, 0.0001f).normalized();
      trail.push_back(fragment);
    }
    HS_EXPECT_EQ(Plot::cartesian_quadrant_trail_gate(clip, trail),
                 Plot::CartesianTrailGateResult::EXACT_FALLBACK);
  }
}

/**
 * @brief Checks Cartesian rejections against per-edge bounds and dense arc taps.
 * @details A rejected trail has no bilinear tap in the render region.
 */
inline void test_cartesian_quadrant_gate_is_conservative() {
  constexpr int W = 288, H = 144;
  Pipeline<W, H, Filter::Screen::AntiAlias<W, H>> pipeline{
      Filter::Screen::AntiAlias<W, H>()};
  hs::random().seed(0xCA47);

  constexpr auto CLIPS = quadrant_clips<W, H>();
  int latitude_rejects = 0, meridian_rejects = 0;
  for (const auto &bounds : CLIPS) {
    const ClipRegion cr{bounds.y0, bounds.y1, bounds.x0, bounds.x1, 1, W, H};
    const auto xc = cr.x_clip();
    const auto cartesian = Plot::make_cartesian_quadrant_clip<W, H>(cr);

    for (int trial = 0; trial < 1000; ++trial) {
      ScratchScope sc(plot_arena());
      constexpr size_t N = 6;
      Fragments trail;
      trail.bind(plot_arena(), N);
      math::Vector p =
          trial % 13 == 0
              ? math::Vector(0.001f, trial % 26 == 0 ? 1.0f : -1.0f, 0.001f)
                    .normalized()
              : rand_unit();
      for (size_t k = 0; k < N; ++k) {
        Fragment f;
        f.pos = p;
        trail.push_back(f);
        math::Vector next = rand_unit();
        if (k == 2 && trial % 17 == 0)
          p = -p;
        else {
          const float hop = trial % 5 == 0   ? 1e-5f
                            : trial % 7 == 0 ? 2.7f
                                             : hs::rand_f(0.01f, 0.7f);
          math::Vector tangent = next - p * math::dot(next, p);
          if (tangent.length() > 1e-4f)
            p = (p * cosf(hop) + tangent.normalized() * sinf(hop)).normalized();
        }
      }

      const auto result = Plot::cartesian_quadrant_trail_gate(cartesian, trail);
      if (result == Plot::CartesianTrailGateResult::EXACT_FALLBACK)
        continue;
      if (result == Plot::CartesianTrailGateResult::LATITUDE_REJECT)
        ++latitude_rejects;
      else
        ++meridian_rejects;
      for (size_t e = 0; e + 1 < trail.size(); ++e) {
        const bool visible = Plot::edge_visible_in_clip<W, H>(
            pipeline, cr, xc, trail[e].pos, trail[e + 1].pos, nullptr);
        if (visible) {
          const auto &a = trail[e].pos;
          const auto &b = trail[e + 1].pos;
          const auto span = Plot::make_geodesic_edge_span(a, b);
          const auto tangent = math::cross(span.axis, a);
          for (int sample = 0; sample <= 4096; ++sample) {
            const float angle = span.total * (sample / 4096.0f);
            const auto sample_pos = sample_reference_arc(a, tangent, angle);
            HS_EXPECT_FALSE((taps_in_clip<W, H>(cr, sample_pos)));
          }
        }
      }
    }
  }
  HS_EXPECT_GT(latitude_rejects, 100);
  HS_EXPECT_GT(meridian_rejects, 100);
}

/**
 * @brief Pins gate_trail_edges to the per-edge edge_visible_in_clip verdicts.
 * @details A false return leaves every byte zero and every edge invisible; a
 *          true return's bytes equal the per-edge predicate.
 */
inline void test_gate_trail_edges_matches_edge_visible() {
  constexpr int TW = 288, TH = 144;
  Pipeline<TW, TH, Filter::Screen::AntiAlias<TW, TH>> pipeline{
      Filter::Screen::AntiAlias<TW, TH>()};
  hs::random().seed(0x60FE);

  const int BANDS[][4] = {
      {0, 72, 0, 144},
      {36, 108, 144, 288},
      {0, 144, 60, 200},
      {100, 144, 0, 288},
  };
  int rejects = 0, visible = 0, culled = 0;
  for (const auto &bd : BANDS) {
    const ClipRegion cr{bd[0], bd[1], bd[2], bd[3], 1, TW, TH};
    const auto xc = cr.x_clip();

    for (int trial = 0; trial < 500; ++trial) {
      ScratchScope sc(plot_arena());
      const size_t n = 2 + static_cast<size_t>(hs::rand_f(0.0f, 38.0f));
      Fragments trail;
      trail.bind(plot_arena(), n);
      math::Vector p = rand_unit();
      for (size_t k = 0; k < n; ++k) {
        Fragment f;
        f.pos = p;
        trail.push_back(f);
        p = random_hop(p, 0.005f, 0.4f);
      }

      uint8_t bits[40];
      const bool any =
          Plot::gate_trail_edges<TW, TH>(pipeline, cr, xc, trail, bits);
      for (size_t e = 0; e + 1 < n; ++e) {
        const bool want = Plot::edge_visible_in_clip<TW, TH>(
            pipeline, cr, xc, trail[e].pos, trail[e + 1].pos, nullptr);
        if (any) {
          HS_EXPECT_TRUE((bits[e] != 0) == want);
        } else {
          HS_EXPECT_EQ(bits[e], 0);
          HS_EXPECT_FALSE(want);
        }
        (want ? visible : culled)++;
      }
      if (!any)
        ++rejects;
    }
  }
  HS_EXPECT_GT(rejects, 20);
  HS_EXPECT_GT(visible, 1000);
  HS_EXPECT_GT(culled, 1000);
}

/**
 * @brief Verifies visible arc samples belong to pieces the clip gate keeps.
 */
inline void test_mesh_clip_cut_separates_band() {
  constexpr int TW = 288, TH = 144;
  constexpr int SWEEP = 128;
  Pipeline<TW, TH, Filter::Screen::AntiAlias<TW, TH>> pipeline{
      Filter::Screen::AntiAlias<TW, TH>()};
  hs::random().seed(0xC07);

  const int BANDS[][4] = {
      {0, 72, 0, 144},
      {36, 108, 144, 288},
      {0, 144, 60, 200},
      {40, 100, 2, 30},
  };
  int cuts = 0, kept = 0, culled = 0;
  long shown_arc = 0, drawn_arc = 0;
  for (const auto &bd : BANDS) {
    const ClipRegion cr{bd[0], bd[1], bd[2], bd[3], 1, TW, TH};
    const auto xc = cr.x_clip();
    const Plot::ClipCutBounds cb = Plot::make_clip_cut_bounds<TW, TH>(cr, xc);

    for (int trial = 0; trial < 300; ++trial) {
      ScratchScope sc(plot_arena());
      Fragment fa, fb;
      fa.pos = rand_unit();
      fb.pos = rand_unit();
      const Plot::GeodesicEdgeSpan es =
          Plot::make_geodesic_edge_span(fa.pos, fb.pos);
      if (!es.have_axis)
        continue;

      float ts[Plot::GEODESIC_CLIP_MAX_SPLITS];
      const int n = Plot::geodesic_clip_splits(fa.pos, fb.pos, es, cb, ts);
      cuts += n;

      const math::Vector perp = math::cross(es.axis, fa.pos);
      Fragments points;
      points.bind(plot_arena(), Plot::Mesh::EDGE_MAX_POINTS);
      points.push_back(Plot::Line::sample_point(fa, fb, es, perp, 0.0f));
      for (int i = 0; i < n; ++i)
        points.push_back(Plot::Line::sample_point(fa, fb, es, perp, ts[i]));
      points.push_back(Plot::Line::sample_point(fa, fb, es, perp, 1.0f));

      uint8_t bits[Plot::Mesh::EDGE_MAX_POINTS - 1];
      Plot::gate_trail_edges<TW, TH>(pipeline, cr, xc, points, bits);
      for (int i = 0; i <= n; ++i)
        (bits[i] != 0 ? kept : culled)++;

      for (int s = 0; s <= SWEEP; ++s) {
        const float t = static_cast<float>(s) / SWEEP;
        const math::Vector p =
            Plot::Line::sample_point(fa, fb, es, perp, t).pos;
        const math::PixelCoords px = math::vector_to_pixel<TW, TH>(p);
        const bool shown = cr.contains_x(static_cast<int>(px.x)) &&
                           cr.contains_y(static_cast<int>(px.y));
        int piece = 0;
        while (piece < n && t > ts[piece])
          ++piece;
        const bool drawn = bits[piece] != 0;
        if (shown)
          HS_EXPECT_TRUE(drawn);
        shown_arc += shown ? 1 : 0;
        drawn_arc += drawn ? 1 : 0;
      }
    }
  }
  HS_EXPECT_GT(cuts, 400);
  HS_EXPECT_GT(kept, 400);
  HS_EXPECT_GT(culled, 400);
  // Tightness: drawn arc stays near the arc the region shows.
  HS_EXPECT_LT(drawn_arc * 2, shown_arc * 3);
}

/**
 * @brief Rendering with gate_trail_edges bytes is pixel-identical to the
 *        inline per-edge cull.
 */
inline void test_rasterize_gate_bits_pixel_parity() {
  constexpr int W = 96, H = 48;
  auto shade = white_shader(0.9f);
  hs::random().seed(0x617E);

  const int CLIPS[3][4] = {
      {0, H / 2, 0, W / 2}, {H / 2, H, W / 2, W}, {0, H, 10, 34}};
  int lit_total = 0;

  for (int trial = 0; trial < 40; ++trial) {
    constexpr size_t WALK = 8;
    math::Vector walk[WALK];
    walk[0] = rand_unit();
    for (size_t i = 1; i < WALK; ++i) {
      walk[i] = random_hop(walk[i - 1], 0.05f, 0.6f);
    }

    for (auto &cl : CLIPS) {
      auto render = [&](hs_test::StubEffect &fx, bool use_bits) {
        Pipeline<W, H, Filter::Screen::AntiAlias<W, H>> filters{
            Filter::Screen::AntiAlias<W, H>()};
        ScratchScope sc(plot_arena());
        Fragments pts;
        bind_trail(pts, walk);
        Canvas c(fx);
        uint8_t bits[WALK - 1];
        std::span<const uint8_t> vis;
        if (use_bits) {
          const ClipRegion &cr = fx.clip();
          const auto xc = cr.x_clip();
          if (!Plot::gate_trail_edges<W, H>(filters, cr, xc, pts, bits))
            return;
          vis = {bits, pts.size() - 1};
        }
        Plot::rasterize<W, H>(
            filters, c, pts, shade,
            {.projection = Plot::RasterProjection::geodesic(vis)});
      };

      std::vector<Pixel> ref(static_cast<size_t>(W) * H);
      {
        hs_test::StubEffect fx(W, H);
        fx.set_clip(cl[0], cl[1], cl[2], cl[3]);
        render(fx, false);
        fx.advance_display();
        hs_test::capture_frame<W, H>(fx, ref);
        lit_total += static_cast<int>(count_lit_region<W, H>(fx));
      }
      {
        hs_test::StubEffect fx(W, H);
        fx.set_clip(cl[0], cl[1], cl[2], cl[3]);
        render(fx, true);
        fx.advance_display();
        std::vector<Pixel> actual;
        hs_test::capture_frame<W, H>(fx, actual);
        HS_EXPECT_EQ(compare_buffers(ref, actual).different_pixels, size_t{0});
      }
    }
  }
  HS_EXPECT_GT(lit_total, 200);
}

/** @brief Chunk culling conservatively covers brute-force ring samples. */
inline void test_visible_chunk_mask_covers_sampled_ring() {
  constexpr int W = 128, H = 64, CHUNKS = 16, SAMPLES = 2048;
  std::array<float, CHUNKS> cosines{}, sines{};
  for (int chunk = 0; chunk < CHUNKS; ++chunk) {
    const double angle = (chunk + 0.5) * 2.0 * std::acos(-1.0) / CHUNKS;
    cosines[chunk] = static_cast<float>(std::cos(angle));
    sines[chunk] = static_cast<float>(std::sin(angle));
  }
  const ClipRegion CLIPS[] = {{0, H, 0, W, 0, W, H},
                              {0, H / 2, 0, W / 2, 0, W, H},
                              {H / 2, H, W / 2, W, 0, W, H}};
  size_t covered = 0;
  size_t culled_quadrants = 0;
  for (const auto &orientation :
       {math::Quaternion(),
        math::Quaternion(0.81f, 0.32f, -0.29f, 0.39f).normalized()}) {
    const auto basis = math::make_basis(orientation, math::Y_AXIS);
    for (float theta : {0.0f, 0.01f, 0.4f, 1.5f, 2.8f, math::PI_F}) {
      const float sin_t = std::sin(theta), cos_t = std::cos(theta);
      for (const auto &clip : CLIPS) {
        HS_CONTEXT("ring theta", static_cast<long long>(theta * 1000));
        const uint32_t mask = Plot::visible_chunk_mask<H, CHUNKS>(
            clip, basis, theta, cos_t, sin_t, 0.01f, 0.01f, cosines.data(),
            sines.data());
        if (!clip.is_full() && mask != 0 && mask != (1u << CHUNKS) - 1)
          ++culled_quadrants;
        for (int sample = 0; sample < SAMPLES; ++sample) {
          const double angle = sample * 2.0 * std::acos(-1.0) / SAMPLES;
          const math::Vector point =
              basis.v * cos_t +
              (basis.u * static_cast<float>(std::cos(angle)) +
               basis.w * static_cast<float>(std::sin(angle))) *
                  sin_t;
          const auto pixel = math::vector_to_pixel<W, H>(point);
          if (pixel.y >= clip.y_start && pixel.y < clip.y_end &&
              pixel.x >= clip.x_start && pixel.x < clip.x_end) {
            ++covered;
            HS_EXPECT_NE(mask & (1u << (sample * CHUNKS / SAMPLES)), 0u);
          }
        }
        if (clip.is_full()) {
          const uint32_t full_pad = Plot::visible_chunk_mask<H, CHUNKS>(
              clip, basis, theta, cos_t, sin_t, math::PI_F, 1.0f,
              cosines.data(), sines.data());
          HS_EXPECT_EQ(full_pad, (1u << CHUNKS) - 1);
        }
      }
    }
  }
  HS_EXPECT_GT(covered, size_t{0});
  HS_EXPECT_GT(culled_quadrants, size_t{0});
}

/** @brief Chunk padding wraps both seams and expands to the full pole mask. */
inline void test_chunk_mask_padding_exact_masks() {
  constexpr int CHUNKS = 8;
  std::array<float, CHUNKS> cosines{}, sines{};
  for (int chunk = 0; chunk < CHUNKS; ++chunk) {
    const float angle = (chunk + 0.5f) * math::TWO_PI_F / CHUNKS;
    cosines[chunk] = cosf(angle);
    sines[chunk] = sinf(angle);
  }
  const auto basis = math::make_basis(math::Quaternion(), math::Y_AXIS);
  const auto mask = [&](int accepted, float theta, float thickness) {
    int midpoint = 0;
    return Plot::chunk_mask_where<CHUNKS>(
        [&](const math::Vector &, float, float) {
          return midpoint++ == accepted;
        },
        basis, theta, cosf(theta), sinf(theta), 0.0f, thickness, cosines.data(),
        sines.data());
  };
  const float EQUATOR = 0.5f * math::PI_F;
  HS_EXPECT_EQ(mask(0, EQUATOR, 0.0f), 0x83u);
  HS_EXPECT_EQ(mask(7, EQUATOR, 0.0f), 0xc1u);
  HS_EXPECT_EQ(mask(0, EQUATOR, 0.01f), 0xc7u);
  HS_EXPECT_EQ(mask(7, EQUATOR, 0.01f), 0xe3u);
  HS_EXPECT_EQ(mask(0, EQUATOR, 2.0f), 0xffu);
  HS_EXPECT_EQ(mask(7, 0.0f, 0.0f), 0xffu);
  HS_EXPECT_EQ(mask(-1, EQUATOR, 2.0f), 0u);
}

} // namespace plot_scan_tests
} // namespace hs_test
