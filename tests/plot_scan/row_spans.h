/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Conservative row spans, cap clipping and chunk traversal tests.
 */

#include "core/render/filter/screen_direct_aa_sink.h"
#include "core/render/plot/contour_layout.h"
#include "tests/plot_scan/fixture.h"
#include "tests/plot_scan/sampling_fixture.h"

namespace hs_test {
namespace plot_scan_tests {

// ============================================================================
// Plot::geodesic_row_span / Plot::planar_row_span — arc-aware clip cull
// ============================================================================

/**
 * @brief Verifies the row-span helpers conservatively cover the rendered arc's
 *        screen-row extent, including the interior latitude bulge where the arc
 *        reaches rows beyond both endpoints.
 */
inline void test_row_span_covers_arc_bulge() {
  constexpr int TW = 288, TH = 144;
  auto row_of = [](const math::Vector &v) {
    return math::vector_to_pixel<TW, TH>(v.normalized()).y;
  };

  hs::random().seed(20260609);
  int bulge_cases = 0; // edges whose arc bulges past both endpoints

  for (int trial = 0; trial < 6000; ++trial) {
    const bool planar = (trial & 1);
    math::Vector a, b;
    math::Basis basis;
    const math::Basis *pb = nullptr;

    if (planar) {
      math::Vector center = rand_cube_vector();
      if (center.length() < 0.1f)
        continue;
      basis = math::make_basis(math::Quaternion(), center.normalized());
      pb = &basis;
      random_disk_edge(basis, a, b);
      // Antipodal-seam edges fall back to the geodesic strategy; skip them.
      if (Plot::at_planar_antipode(a, basis) ||
          Plot::at_planar_antipode(b, basis))
        continue;
    } else {
      math::Vector ra = rand_cube_vector();
      math::Vector rb = rand_cube_vector();
      if (ra.length() < 0.1f || rb.length() < 0.1f)
        continue;
      a = ra.normalized();
      b = rb.normalized();
      if (math::angle_between(a, b) < 0.05f)
        continue;
    }

    // Dense ground truth for the rendered arc's row extent.
    float t_lo = 1e9f, t_hi = -1e9f;
    constexpr int N = 2000;
    Plot::ChartPoint p1{}, p2{};
    float ang = 0.0f;
    math::Vector vperp = a;
    if (planar) {
      p1 = Plot::azimuthal_project(a, basis);
      p2 = Plot::azimuthal_project(b, basis);
    } else {
      ang = math::angle_between(a, b);
      vperp = math::cross(math::cross(a, b).normalized(), a);
    }
    for (int i = 0; i <= N; ++i) {
      float t = static_cast<float>(i) / N;
      math::Vector p =
          planar ? Plot::azimuthal_unproject(p1.x + (p2.x - p1.x) * t,
                                             p1.y + (p2.y - p1.y) * t, basis)
                 : (sample_reference_arc(a, vperp, ang * t));
      float r = row_of(p);
      t_lo = std::min(t_lo, r);
      t_hi = std::max(t_hi, r);
    }

    float n_lo, n_hi;
    if (pb != nullptr)
      Plot::planar_row_span<TH>(a, b, Plot::make_planar_edge_span(a, b, *pb),
                                n_lo, n_hi);
    else
      Plot::geodesic_row_span<TH>(a, b, Plot::make_geodesic_edge_span(a, b),
                                  n_lo, n_hi);

    // Span must conservatively contain the arc (sub-pixel tolerance for fast-math).
    HS_EXPECT_LE(n_lo, t_lo + 0.25f);
    HS_EXPECT_GE(n_hi, t_hi - 0.25f);

    // Count edges whose interior bulges past the endpoints.
    float e_lo = std::min(row_of(a), row_of(b));
    float e_hi = std::max(row_of(a), row_of(b));
    if (t_lo < e_lo - 1.0f || t_hi > e_hi + 1.0f)
      bulge_cases++;
  }

  HS_EXPECT_GT(bulge_cases, 500);

  // Exact-antipodal geodesic edges: ground truth is the semicircle about
  // stable_perpendicular_axis.
  for (int trial = 0; trial < 500; ++trial) {
    math::Vector ra = rand_cube_vector();
    if (ra.length() < 0.1f)
      continue;
    math::Vector a = ra.normalized();
    math::Vector b = a * -1.0f;
    math::Vector axis = Plot::stable_perpendicular_axis(a);
    math::Vector vperp = math::cross(axis, a);

    float t_lo = 1e9f, t_hi = -1e9f;
    constexpr int N = 2000;
    for (int i = 0; i <= N; ++i) {
      float t = static_cast<float>(i) / N;
      math::Vector p = sample_reference_arc(a, vperp, math::PI_F * t);
      float r = row_of(p);
      t_lo = std::min(t_lo, r);
      t_hi = std::max(t_hi, r);
    }

    float n_lo, n_hi;
    Plot::geodesic_row_span<TH>(a, b, Plot::make_geodesic_edge_span(a, b), n_lo,
                                n_hi);
    HS_EXPECT_LE(n_lo, t_lo + 0.25f);
    HS_EXPECT_GE(n_hi, t_hi - 0.25f);
  }
}

/**
 * @brief Verifies cap_may_touch_clip never rejects a cap that reaches the
 *        clip's render region.
 * @details Only false positives are admissible.
 */
inline void test_cap_may_touch_clip_is_conservative() {
  constexpr int W = 288, H = 144;
  hs::random().seed(0xCA9C);

  const int CLIPS[][5] = {
      {0, H / 2, 0, W / 2, 0},  {0, H / 2, W / 2, W, 2},
      {H / 2, H, 0, W / 2, 0},  {H / 2, H, W / 2, W, 1},
      {20, H - 20, 40, 200, 0}, {0, H, 0, W, 0},
  };

  int rejects = 0, reaches = 0;
  for (const auto &bounds : CLIPS) {
    ClipRegion cr;
    cr.w = W;
    cr.h = H;
    cr.y_start = bounds[0];
    cr.y_end = bounds[1];
    cr.x_start = bounds[2];
    cr.x_end = bounds[3];
    cr.margin = bounds[4];

    for (int trial = 0; trial < 300; ++trial) {
      math::Vector d = rand_cube_vector();
      if (d.length() < 0.1f)
        continue;
      const math::Vector dir = d.normalized();
      const float half_angle = hs::rand_f(0.01f, 1.2f);
      const bool passed = Plot::cap_may_touch_clip<H>(cr, dir, half_angle);
      if (!passed)
        rejects++;

      const math::Basis basis = math::make_basis(math::Quaternion(), dir);
      bool reached = false;
      for (int i = 0; i <= 24 && !reached; ++i) {
        const float t = half_angle * static_cast<float>(i) / 24.0f;
        for (int j = 0; j < 64; ++j) {
          const float az = 2.0f * math::PI_F * static_cast<float>(j) / 64.0f;
          const math::Vector rim = basis.u * cosf(az) + basis.w * sinf(az);
          const math::Vector p = (dir * cosf(t) + rim * sinf(t)).normalized();
          const float row =
              math::phi_to_y<H>(acosf(hs::clamp(p.y, -1.0f, 1.0f)));
          float lam = atan2f(p.z, p.x);
          if (lam < 0.0f)
            lam += 2.0f * math::PI_F;
          const int col =
              std::min(W - 1, static_cast<int>(lam * W / (2.0f * math::PI_F)));
          if (row >= cr.render_y_start() && row < cr.render_y_end() &&
              cr.contains_x(col)) {
            reached = true;
            break;
          }
        }
      }
      if (reached) {
        reaches++;
        HS_EXPECT_TRUE(passed);
      }
    }
  }

  HS_EXPECT_GT(rejects, 100);
  HS_EXPECT_GT(reaches, 100);
}

/** @brief A star's cap includes antialias taps that reach the clipped row. */
inline void test_planar_star_cap_keeps_aa_row() {
  constexpr int W = 96, H = 20;
  constexpr int TOP = 10;
  constexpr float RADIUS = 0.01f;
  constexpr int SIDES = 5;
  const auto center = math::pixel_to_vector<W, H>(24.25f, 9.2f);
  const auto basis = math::make_basis(math::Quaternion(), center);
  auto draw = [&](bool gated) {
    StubEffect effect(W, H);
    effect.set_clip(TOP, H, 0, W);
    effect.set_margin(0);
    {
      Canvas canvas(effect);
      const ClipRegion &clip = canvas.clip();
      if (!gated || Plot::planar_star_cap_visible<W, H>(
                        clip, Plot::make_cap_center(clip, center),
                        Plot::make_cap_center(clip, -center), RADIUS, 0.0f)) {
        ScratchScope scope(scratch_arena_a);
        Fragments points;
        points.bind(scratch_arena_a, 2 * SIDES + 2);
        Plot::Star<Plot::PlanarProjection>::sample_positions(
            points, Render::Star(basis, RADIUS, SIDES));
        Filter::Screen::DirectAntiAliasSink<W, H> sink;
        sink.prepare(canvas);
        auto shade = [](const math::Vector &, Fragment &fragment) {
          fragment.color = Color4(Pixel(65535, 65535, 65535), 1.0f);
        };
        Plot::rasterize<W, H, Plot::PLANAR_CHORD_RASTER_CONFIG>(
            sink, canvas, points, shade,
            {.projection = Plot::RasterProjection::planar(basis),
             .omit_end = true});
      }
    }
    effect.advance_display();
    return effect.get_pixel(24, TOP).r;
  };
  const uint16_t reference = draw(false);
  HS_EXPECT_GT(reference, 0);
  HS_EXPECT_EQ(draw(true), reference);
}

/**
 * @brief Checks one for_each_chunk_span walk against chunk_end and the mask.
 * @tparam CHUNKS Chunk count under test.
 */
template <int CHUNKS> inline void check_chunk_spans(int lut_n, uint32_t mask) {
  HS_CONTEXT("chunks / lut_n", CHUNKS, lut_n);
  struct Span {
    int begin, end;
    bool visible;
  };
  std::vector<Span> spans;
  Plot::for_each_chunk_span<CHUNKS>(
      lut_n, mask,
      [&](int begin, int end) { spans.push_back({begin, end, true}); },
      [&](int begin, int end) { spans.push_back({begin, end, false}); });
  HS_EXPECT_EQ(static_cast<int>(spans.size()), CHUNKS);
  if (static_cast<int>(spans.size()) != CHUNKS)
    return;
  for (int c = 0; c < CHUNKS; ++c) {
    const int begin = (c * lut_n + CHUNKS - 1) / CHUNKS;
    HS_EXPECT_EQ(spans[c].begin, begin);
    HS_EXPECT_EQ(spans[c].end, Plot::chunk_end<CHUNKS>(c, lut_n));
    HS_EXPECT_EQ(spans[c].visible, ((mask >> c) & 1u) != 0);
    if (c > 0)
      HS_EXPECT_EQ(spans[c].begin, spans[c - 1].end);
  }
  HS_EXPECT_EQ(spans.front().begin, 0);
  HS_EXPECT_EQ(spans.back().end, lut_n);
}

/**
 * @brief Verifies for_each_chunk_span tiles [0, lut_n) in chunk order and
 *        routes each chunk by its mask bit.
 */
inline void test_for_each_chunk_span_tiles_columns() {
  const uint32_t MASKS[] = {0u, 0xFFFFFFFFu, 0x5u, 0xA5A5A5A5u, 0x80000001u};
  for (int lut_n : {0, 1, 5, 16, 17, 31, 32, 33, 100, 288}) {
    for (uint32_t mask : MASKS) {
      check_chunk_spans<1>(lut_n, mask & 1u);
      check_chunk_spans<16>(lut_n, mask & 0xFFFFu);
      check_chunk_spans<32>(lut_n, mask);
    }
  }
}

} // namespace plot_scan_tests
} // namespace hs_test
