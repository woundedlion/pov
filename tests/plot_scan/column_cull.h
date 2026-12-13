/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Swept edge culls conservatively retain visible column bands.
 */

#include "tests/plot_scan/fixture.h"

namespace hs_test {
namespace plot_scan_tests {

/** @brief Per-site widths, the window cap's included, contain the required columns and taps about the shared centre.
 * @tparam W Canvas width in columns. */
template <int W> inline void check_column_band_containment() {
  HS_CONTEXT("width", W);
  constexpr float COLUMN = math::RADIANS_PER_COLUMN<W>;
  int point_failures = 0, swept_failures = 0, cap_failures = 0,
      clip_failures = 0;
  float max_rounding = 0.0f;
  float max_cap_rounding = 0.0f;
  for (int rs = 0; rs < W; ++rs) {
    for (int count = 0; count < W; ++count) {
      const int end = rs + count;
      const ClipRegion::XClip xc{rs, end % W, true, end >= W};
      const auto band = Plot::ColumnBand::of(xc);
      const auto point = band.span(W, band.point_half(W));
      const auto swept = band.span(W, band.swept_half(W));
      const auto cap = band.span(W, band.cap_half(W));
      const auto clip = band.span(W, band.clip_half(W));
      const auto tap = band.template tap_reach<W>();
      const auto planes = band.template half_planes<W>(
          band.swept_half(W), Plot::ColumnBand::SWEPT_ROUNDING);
      const float cell_start = (float(rs) - 2.5f) * COLUMN;
      const float cell_end = cell_start + (float(count) + 4.0f) * COLUMN;
      max_rounding = fmaxf(max_rounding, cell_end - swept.hi * COLUMN);
      point_failures +=
          !(tap.lo <= rs - 1 && tap.hi >= end && point.lo <= rs - 1 &&
            point.hi >= end && point.lo <= tap.lo && point.hi >= tap.hi);
      swept_failures += !(swept.lo <= rs - 2.5f && swept.hi >= end + 1.5f &&
                          swept.lo <= tap.lo && swept.hi >= tap.hi &&
                          planes.start <= cell_start && planes.end >= cell_end);
      cap_failures += !(cap.lo <= rs - 1 && cap.hi >= end + 1 &&
                        cap.lo <= tap.lo && cap.hi >= tap.hi);
      clip_failures += !(clip.lo <= rs - 3 && clip.hi >= end + 2 &&
                         clip.lo <= tap.lo && clip.hi >= tap.hi);
      ClipRegion region;
      region.w = W;
      region.h = 20;
      region.y_end = 20;
      region.x_start = rs;
      region.x_end = end % W;
      region.margin = 0;
      const auto clip_gate = Plot::ClipBand<W, 20>::of(region);
      const auto cap_gate = Plot::cap_columns(region);
      if (cap_gate.active && end < W) {
        const auto window_gate =
            Plot::cap_window_columns<W>(Spacetime::TimeWindow{rs, end, true});
        HS_EXPECT_NEAR(window_gate.longitude, cap_gate.longitude, 1e-5f);
        HS_EXPECT_NEAR(window_gate.half_width, cap_gate.half_width, 1e-5f);
      }
      const float required_cap_centre =
          (rs + float(count) * 0.5f) * math::TWO_PI_F / W;
      const float required_cap_half =
          (float(count) * 0.5f + 1.0f) * math::TWO_PI_F / W;
      const float cap_lo = cap_gate.longitude - cap_gate.half_width;
      const float cap_hi = cap_gate.longitude + cap_gate.half_width;
      max_cap_rounding = fmaxf(
          max_cap_rounding, required_cap_centre + required_cap_half - cap_hi);
      HS_EXPECT_LE(cap_lo - Plot::CAP_ATAN2_PAD,
                   required_cap_centre - required_cap_half);
      HS_EXPECT_GE(cap_hi + Plot::CAP_ATAN2_PAD,
                   required_cap_centre + required_cap_half);
      HS_EXPECT_EQ(clip_gate.x_center, band.centre(W));
      HS_EXPECT_EQ((clip_gate.x_half + Plot::ClipBand<W, 20>::PAD),
                   (count + 5) * 0.5f);
      const Plot::SweptEdgeCull<W> cull(xc, 1.0f, -1.0f);
      for (float angle :
           {cell_start, cell_end, (rs - 1) * COLUMN, end * COLUMN}) {
        const math::Vector p(cosf(angle), 0.0f, sinf(angle));
        HS_EXPECT_FALSE(cull.rejects(&p, 1, 0.0f));
      }
      for (float column :
           {float(rs - 3), float(end + 2), float(rs - 1), float(end)}) {
        const math::PixelCoords p{column, 10.0f};
        HS_EXPECT_TRUE(clip_gate.may_reach(p, p, 0.0f));
      }
      const auto cuts = band.template cut_columns<W>(Plot::CLIP_CUT_COL_PAD);
      HS_EXPECT_EQ(cuts[0], math::wrap(rs - Plot::CLIP_CUT_COL_PAD, W));
      HS_EXPECT_EQ(cuts[1], math::wrap(end + Plot::CLIP_CUT_COL_PAD, W));
      HS_EXPECT_EQ(band.centre(W), rs + (count - 1) * 0.5f);
    }
  }
  HS_EXPECT_EQ(point_failures, 0);
  HS_EXPECT_EQ(swept_failures, 0);
  HS_EXPECT_EQ(cap_failures, 0);
  HS_EXPECT_EQ(clip_failures, 0);
  HS_EXPECT_GT(max_rounding, 0.0f);
  HS_EXPECT_LE(max_rounding, Plot::ColumnBand::SWEPT_ROUNDING);
  HS_EXPECT_LE(max_cap_rounding, 0x1p-19f);
  // Product errors sum to 2^-21; the sum and endpoint round by 2^-21 each.
  HS_EXPECT_GE(Plot::ColumnBand::SWEPT_ROUNDING - 0x1p-21f, 3.0f * 0x1p-21f);
}

/** @brief Each clip consumer's band contains the anti-alias tap reach.
 * @tparam W Canvas width in columns. */
template <int W> inline void check_column_band_consumers() {
  constexpr int H = 20;
  constexpr float COLUMN = math::RADIANS_PER_COLUMN<W>;
  hs_test::StubEffect effect(W, H);
  Plot::PointRoute<W, H> route;
  Filter::Screen::DirectAntiAliasSink<W, H> sink;
  for (int rs = 0; rs < W; ++rs) {
    for (int count : {1, W / 4, W / 2, W - rs}) {
      if (rs + count > W)
        continue;
      for (int margin : {0, 1, 4}) {
        effect.advance_display();
        effect.set_margin(margin);
        effect.set_clip(0, H, rs, rs + count);
        Canvas canvas(effect);
        const auto xc = canvas.clip().x_clip();
        if (!xc.active)
          continue;
        const int end = xc.re + (xc.wrap ? W : 0);
        const auto clip = Plot::ClipBand<W, H>::of(canvas.clip());
        const float COLUMN_HALF = clip.x_half + Plot::ClipBand<W, H>::PAD;
        const auto cap = Plot::cap_columns(canvas.clip());
        const auto cuts = Plot::ColumnBand::of(xc).template cut_columns<W>(
            Plot::CLIP_CUT_COL_PAD);
        const auto cull = Plot::SweptEdgeCull<W>::template of<H>(canvas);
        route.prepare(canvas, 0.0f);
        sink.prepare(canvas);
        HS_CONTEXT("band", rs, count);
        HS_CONTEXT("margin", margin);
        HS_EXPECT_LE(clip.x_center - COLUMN_HALF, xc.rs - 2.5f);
        HS_EXPECT_GE(clip.x_center + COLUMN_HALF, end + 1.5f);
        HS_EXPECT_LE(cap.longitude - cap.half_width, (xc.rs - 1) * COLUMN);
        HS_EXPECT_GE(cap.longitude + cap.half_width + Plot::CAP_ATAN2_PAD,
                     (end + 1) * COLUMN);
        HS_EXPECT_EQ(cuts[0], math::wrap(xc.rs - Plot::CLIP_CUT_COL_PAD, W));
        HS_EXPECT_EQ(cuts[1], math::wrap(end + Plot::CLIP_CUT_COL_PAD, W));
        for (float column : {float(xc.rs) - 2.25f, float(xc.rs) - 0.75f,
                             float(end) - 0.25f, float(end) + 1.25f}) {
          const math::Vector p(cosf(column * COLUMN), 0.0f,
                               sinf(column * COLUMN));
          const math::PixelCoords projected{column, H * 0.5f};
          HS_EXPECT_TRUE(clip.may_reach(projected, projected, 0.0f));
          HS_EXPECT_FALSE(cull.rejects(&p, 1, 0.0f));
          if (column < xc.rs - 1 || column > end)
            continue;
          bool shaded = false;
          route.plot(
              sink, canvas, p, [&] { return p; },
              [&] {
                shaded = true;
                return Color4{};
              });
          HS_EXPECT_TRUE(shaded);
        }
      }
    }
  }
}

/** @brief Shipped widths and a narrow width retain every cull band's tap and
 * cell coverage. */
inline void test_column_bands_contain_tap_reach() {
  check_column_band_containment<16>();
  check_column_band_containment<96>();
  check_column_band_containment<288>();
  check_column_band_consumers<16>();
  check_column_band_consumers<96>();
  check_column_band_consumers<288>();
}

/** @brief Accepts points in the row band whose owner or either neighbour is unclipped. */
template <int W>
inline bool reaches_band(const math::Vector &p,
                         const ClipRegion::XClip &columns, float top,
                         float bottom) {
  const float column = math::vector_to_column<W>(p);
  const int owner = math::fast_wrap(int(floorf(column + 0.5f)), W);
  return p.y <= top && p.y >= bottom &&
         (!columns.active || !columns.clipped(owner) ||
          !columns.clipped(math::fast_wrap(owner + 1, W)) ||
          !columns.clipped(math::fast_wrap(owner - 1, W)));
}

/** @brief The swept edge cull never rejects an edge whose arcs over the frame
 * reach the draw's band. */
inline void test_column_edge_cull_is_conservative() {
  constexpr int W = 288, H = 144;
  ScratchScope scope(scratch_arena_a);
  Spacetime::Worldlines<> motion;
  motion.bind(scratch_arena_a, 2);
  uint32_t rejected = 0, checked = 0;
  hs::random().seed(20261021u);
  for (const auto band :
       {std::array<int, 4>{0, 72, 0, 144}, std::array<int, 4>{0, 72, 144, 288},
        std::array<int, 4>{36, 72, 100, 136}, std::array<int, 4>{0, H, 30, 230},
        std::array<int, 4>{0, 30, 0, W}, std::array<int, 4>{110, H, 0, 144}}) {
    hs_test::StubEffect effect(W, H);
    effect.set_clip(band[0], band[1], band[2], band[3]);
    Canvas canvas(effect);
    const float top = Plot::SweptEdgeCull<W>::top_of<H>(canvas);
    const float bottom = Plot::SweptEdgeCull<W>::bottom_of<H>(canvas);
    const auto columns = canvas.render_x_clip();
    const auto cull = Plot::SweptEdgeCull<W>::of<H>(canvas);
    for (float radians : {0.0f, 0.01f, 0.06f}) {
      for (int trial = 0; trial < 4000; ++trial) {
        const auto a = hs_test::rand_unit();
        const auto edge_axis =
            math::cross(a, hs_test::rand_unit()).normalized();
        const float edge_angle = hs::rand_f(0.0f, 0.7f);
        const auto b =
            math::rotate(a, math::make_rotation(edge_axis, edge_angle));
        const auto a_axis = hs_test::rand_unit();
        const float a_angle = hs::rand_f(0.0f, radians);
        const auto a1 = math::rotate(a, math::make_rotation(a_axis, a_angle));
        const auto b_axis = hs_test::rand_unit();
        const float b_angle = hs::rand_f(0.0f, radians);
        const auto b1 = math::rotate(b, math::make_rotation(b_axis, b_angle));
        if (trial % 100 == 0) {
          motion.begin_frame(2, false);
          motion.capture_end(0, a);
          motion.capture_end(1, b);
          motion.begin_frame(2, true);
          motion.capture_end(0, a1);
          motion.capture_end(1, b1);
          Plot::EdgeWorldsheet reference, gated;
          reference.prepare<W, H>(motion, 0, 1, nullptr, 0.0f, false);
          const bool hidden = cull.rejects(
              {reference.bases[0].v1, reference.bases[1].v1, reference.ends[0],
               reference.ends[1]},
              reference.deviation + Plot::EdgeWorldsheet::HULL_PAD);
          Plot::g_geodesic_edge_span_builds = 0;
          const bool prepared = gated.prepare<W, H>(motion, 0, 1, nullptr, 0.0f,
                                                    false, true, &cull);
          HS_EXPECT_EQ(prepared, !hidden);
          HS_EXPECT_EQ(Plot::g_geodesic_edge_span_builds, hidden ? 0u : 2u);
        }
        const bool rejects = cull.rejects({a, a1, b, b1}, 1e-4f);
        rejected += rejects;
        bool reaches = false;
        for (int move = 0; move <= 8 && !reaches; ++move) {
          const float u = float(move) / 8.0f;
          const auto ma = math::nlerp_unit(a, a1, u);
          const auto mb = math::nlerp_unit(b, b1, u);
          for (int k = 0; k <= 32 && !reaches; ++k) {
            const auto p = math::slerp(ma, mb, float(k) / 32.0f);
            reaches = reaches_band<W>(p, columns, top, bottom);
          }
        }
        checked += reaches;
        if (reaches)
          HS_EXPECT(!rejects, "a reachable edge is kept");
      }
    }
  }
  std::printf("  [column edge cull] rejected %u, reachable %u\n", rejected,
              checked);
  HS_EXPECT_GT(rejected, 1000u);
  HS_EXPECT_GT(checked, 20000u);
}

/** @brief A canvas's column cull keeps every padded polyline, or the padded
 *         cap around it, that can reach the walk's rows and band. */
inline void test_column_edge_cull_keeps_padded_point_sets() {
  const Plot::SweptEdgeCull<288> NORTHERN_ROWS({}, 1.0f, 0.25f);
  const math::Vector ANTIPODAL[] = {math::X_AXIS, -math::X_AXIS};
  HS_EXPECT_FALSE(NORTHERN_ROWS.rejects(ANTIPODAL, 2, 0.0f));
  const math::Vector southern[] = {
      math::Vector(1.0f, -1.0f, 0.0f).normalized(),
      math::Vector(1.0f, -1.0f, 0.1f).normalized()};
  HS_EXPECT_TRUE(NORTHERN_ROWS.rejects(southern, 2, 0.0f));
  const auto poles = []<int HEIGHT>() {
    constexpr int WIDTH = 288;
    hs_test::StubEffect effect(WIDTH, HEIGHT);
    Canvas canvas(effect);
    const auto cull = Plot::SweptEdgeCull<WIDTH>::of<HEIGHT>(canvas);
    const math::Vector NORTH{0.0f, 1.0f, 0.0f};
    const math::Vector SOUTH{0.0f, -1.0f, 0.0f};
    if constexpr (HEIGHT == 20 || HS_DISPLAY_PROFILE == 0) {
      HS_EXPECT_EQ(Plot::SweptEdgeCull<WIDTH>::top_of<HEIGHT>(canvas), 1.0f);
      HS_EXPECT_EQ(Plot::SweptEdgeCull<WIDTH>::bottom_of<HEIGHT>(canvas),
                   -1.0f);
      HS_EXPECT_FALSE(cull.rejects(&NORTH, 1, 0.0f));
      HS_EXPECT_FALSE(cull.rejects(&SOUTH, 1, 0.0f));
    }
  };
  poles.template operator()<20>();
  poles.template operator()<144>();
  constexpr int W = 288, H = 144;
  uint32_t rejected = 0, cap_rejected = 0, reachable = 0;
  hs::random().seed(20261022u);
  for (const auto band :
       {std::array<int, 4>{36, 72, 0, 144}, std::array<int, 4>{0, 72, 144, 288},
        std::array<int, 4>{110, H, 30, 230}}) {
    hs_test::StubEffect effect(W, H);
    effect.set_clip(band[0], band[1], band[2], band[3]);
    Canvas canvas(effect);
    const auto cull = Plot::SweptEdgeCull<W>::of<H>(canvas);
    const float top = Plot::SweptEdgeCull<W>::top_of<H>(canvas);
    const float bottom = Plot::SweptEdgeCull<W>::bottom_of<H>(canvas);
    HS_EXPECT_NEAR(top,
                   cosf(fmaxf(0.0f, math::DisplayGeometry<H>::row_to_phi(
                                        float(band[0] - 2)))),
                   1e-6f);
    const auto &columns = canvas.render_x_clip();
    for (float pad : {0.0f, 0.02f, 0.06f}) {
      for (int trial = 0; trial < 1500; ++trial) {
        const int count = 2 + trial % 8;
        math::Vector points[9];
        points[0] = hs_test::rand_unit();
        for (int i = 1; i < count; ++i) {
          const auto axis =
              math::cross(points[i - 1], hs_test::rand_unit()).normalized();
          const float angle = hs::rand_f(0.0f, 0.08f);
          points[i] =
              math::rotate(points[i - 1], math::make_rotation(axis, angle));
        }
        float reach = 1.0f;
        for (int i = 0; i < count; ++i)
          reach = fminf(reach, math::dot(points[count / 2], points[i]));
        const bool rejects = cull.rejects(points, count, pad);
        const bool cap_rejects =
            cull.rejects(&points[count / 2], 1,
                         pad + sqrtf(fmaxf(0.0f, 2.0f - 2.0f * reach)));
        rejected += rejects;
        cap_rejected += cap_rejects;
        bool reaches = false;
        for (int i = 0; i + 1 < count && !reaches; ++i)
          for (int k = 0; k <= 16 && !reaches; ++k) {
            const math::Vector at =
                math::slerp(points[i], points[i + 1], float(k) / 16.0f);
            const math::Vector west =
                math::cross(math::Y_AXIS, at).magnitude() > 1e-4f
                    ? math::cross(math::Y_AXIS, at).normalized()
                    : math::X_AXIS;
            const math::Vector north = math::cross(at, west);
            for (int d = 0; d <= 8 && !reaches; ++d) {
              const float angle = math::TWO_PI_F * float(d) / 8.0f;
              const math::Vector p =
                  d == 8
                      ? at
                      : (at + (west * cosf(angle) + north * sinf(angle)) * pad)
                            .normalized();
              reaches = reaches_band<W>(p, columns, top, bottom);
            }
          }
        reachable += reaches;
        if (reaches) {
          HS_EXPECT(!rejects, "a reachable polyline is kept");
          HS_EXPECT(!cap_rejects, "a reachable polyline's cap is kept");
        }
      }
    }
  }
  std::printf("  [column point-set cull] rejected %u, cap %u, reachable %u\n",
              rejected, cap_rejected, reachable);
  HS_EXPECT_GT(rejected, 1000u);
  HS_EXPECT_GT(cap_rejected, 1000u);
  HS_EXPECT_GT(reachable, 2800u);
}

/** @brief Column culls retain points inside widened filter margins. */
inline void test_column_edge_cull_honors_render_margin() {
  constexpr int W = 288, H = 144;
  for (const int margin : {1, 3, 5}) {
    hs_test::StubEffect effect(W, H);
    effect.set_clip(40, 60, 0, W);
    effect.set_margin(margin);
    Canvas canvas(effect);
    const auto cull = Plot::SweptEdgeCull<W>::of<H>(canvas);
    for (const float row : {37.0f, 63.0f}) {
      const float phi = math::DisplayGeometry<H>::row_to_phi(row);
      const math::Vector point(sinf(phi), cosf(phi), 0.0f);
      HS_EXPECT_EQ(cull.rejects(&point, 1, 0.0f), margin == 1);
    }
    for (const float row : {32.0f, 68.0f}) {
      const float phi = math::DisplayGeometry<H>::row_to_phi(row);
      const math::Vector point(sinf(phi), cosf(phi), 0.0f);
      HS_EXPECT_TRUE(cull.rejects(&point, 1, 0.0f));
    }
  }
}

/** @brief Physical northern AA support keeps visible points and swept arcs. */
inline void test_column_physical_north_cap() {
  constexpr int W = 288, H = 144;
  constexpr math::LatitudeGeometry GEOMETRY(H, 0.02f * math::PI_F,
                                            0.98f * math::PI_F);
  const float top =
      Plot::SweptEdgeCull<W>::physical_top(GEOMETRY.row_to_phi(-1.0f));
  const auto point = [&](float row, float longitude) {
    const float phi = GEOMETRY.row_to_phi(row);
    return math::Vector(sinf(phi) * cosf(longitude), cosf(phi),
                        sinf(phi) * sinf(longitude));
  };
  const auto reaches = [&](const math::Vector &a, const math::Vector &b,
                           const math::Vector &a1, const math::Vector &b1) {
    Plot::EdgeWorldsheet frame{};
    frame.bases[0].v1 = a;
    frame.bases[1].v1 = a1;
    frame.ends[0] = b;
    frame.ends[1] = b1;
    return frame.reaches_rows<W>(top, -1.0f);
  };
  for (const float row : {-0.5f, -2.5f}) {
    const auto a = point(row, 0.0f);
    const auto b = point(row, 0.02f);
    const auto taps = Filter::Screen::splat_taps<W, H>(
        40.25f, GEOMETRY.phi_to_row(math::fast_acos(a.y)));
    const bool visible = taps.y0_physical || taps.y1_physical;
    HS_CONTEXT("physical row tenths", int(row * 10.0f));
    HS_EXPECT_EQ(visible, row == -0.5f);
    HS_EXPECT_EQ(reaches(a, a, a, a), visible);
    HS_EXPECT_EQ(reaches(a, b, a, b), visible);
  }
  uint32_t visible = 0, rejected = 0;
  for (int history = 0; history < 160; ++history) {
    const float row = -2.7f + 0.03f * float(history);
    const auto a = point(row, 0.0f);
    const auto b = point(row + 0.1f, 0.04f);
    const auto a1 = point(row + 0.2f, 0.03f);
    const auto b1 = point(row - 0.1f, 0.07f);
    const bool kept = reaches(a, b, a1, b1);
    rejected += !kept;
    for (int time = 0; time <= 8; ++time) {
      const float t = float(time) / 8.0f;
      const auto start = math::nlerp_unit(a, a1, t);
      const auto end = math::nlerp_unit(b, b1, t);
      for (int sample = 0; sample <= 16; ++sample) {
        const auto p = math::slerp(start, end, float(sample) / 16.0f);
        const float y = GEOMETRY.phi_to_row(math::fast_acos(p.y));
        const auto taps = Filter::Screen::splat_taps<W, H>(40.25f, y);
        if (taps.y0_physical || taps.y1_physical) {
          ++visible;
          HS_CONTEXT("physical cap history", history);
          HS_EXPECT(kept, "a swept arc with physical AA support is kept");
        }
      }
    }
  }
  HS_EXPECT_GT(visible, 10000u);
  HS_EXPECT_GT(rejected, 20u);
}

} // namespace plot_scan_tests
} // namespace hs_test
