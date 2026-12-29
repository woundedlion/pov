/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Ring sample geometry and direct-sink rendering tests.
 */

#include "tests/plot_scan/fixture.h"
#include "tests/plot_scan/raster_fixture.h"
#include "tests/plot_scan/sampling_fixture.h"

namespace hs_test {
namespace plot_scan_tests {

// ============================================================================
// Plot::Ring::sample
// ============================================================================

/** @brief Computes the arc-length scale of a ring's v1.
 * @param radius Polar radius in quarter turns.
 * @return Sine of the polar angle. */
inline float ring_arc_scale(float radius) {
  return sinf(radius * (math::PI_F / 2.0f));
}

/**
 * @brief Verifies a ring drawn on the strided LUT grid stays an unbroken curve
 *        tracking the full-W control grid, for radii where the stride thins.
 * @details The lit set stays one 8-connected component (columns wrap), and
 *          each render's lit pixels have a lit pixel of the other within one
 *          pixel.
 */
inline void test_ring_draw_stride_tracks_full_grid() {
  constexpr int W = 96, H = 48;
  auto shade = white_shader(1.0f);

  const math::Vector CENTERS[] = {math::Vector(0, 1, 0),
                                  math::Vector(0.3f, 0.8f, 0.5f),
                                  math::Vector(1, 0, 0)};
  for (const math::Vector &center : CENTERS) {
    math::Basis b = math::make_basis(math::Quaternion(1, 0, 0, 0), center);
    for (float radius : {0.06f, 0.15f, 0.3f}) {
      HS_EXPECT_GT(Plot::ring_lut_stride<W>(ring_arc_scale(radius)), 1);

      auto render = [&](auto &&draw_one) {
        std::vector<uint8_t> mask(static_cast<size_t>(W) * H, 0);
        hs_test::StubEffect fx(W, H);
        Pipeline<W, H> filters;
        {
          Canvas c(fx);
          draw_one(filters, c);
        }
        fx.advance_display();
        for (int y = 0; y < H; ++y)
          for (int x = 0; x < W; ++x)
            mask[static_cast<size_t>(y) * W + x] =
                is_black(fx.get_pixel(x, y)) ? 0 : 1;
        return mask;
      };

      std::vector<uint8_t> ref =
          render([&](Pipeline<W, H> &filters, Canvas &c) {
            Plot::draw_fragments<W, H>(
                filters, c, {}, shade, {.capacity = W + 2, .omit_end = true},
                [&](Fragments &pts) {
                  Plot::Ring::sample(pts, Render::Ring(b, radius), W);
                });
          });
      std::vector<uint8_t> cur =
          render([&](Pipeline<W, H> &filters, Canvas &c) {
            Plot::Ring::draw<W, H>(filters, c, Render::Ring(b, radius), shade);
          });

      int lit = 0, seed = -1;
      for (int i = 0; i < W * H; ++i)
        if (cur[static_cast<size_t>(i)]) {
          ++lit;
          if (seed < 0)
            seed = i;
        }
      HS_EXPECT_GT(lit, 0);
      if (seed < 0)
        continue;

      // One 8-connected component: a beaded ring splits into many.
      std::vector<uint8_t> seen(static_cast<size_t>(W) * H, 0);
      std::vector<int> stack{seed};
      seen[static_cast<size_t>(seed)] = 1;
      int reached = 0;
      while (!stack.empty()) {
        int i = stack.back();
        stack.pop_back();
        ++reached;
        int y = i / W, x = i % W;
        for (int dy = -1; dy <= 1; ++dy)
          for (int dx = -1; dx <= 1; ++dx) {
            int ny = y + dy;
            if (ny < 0 || ny >= H)
              continue;
            int nx = ((x + dx) % W + W) % W;
            size_t j = static_cast<size_t>(ny) * W + nx;
            if (cur[j] && !seen[j]) {
              seen[j] = 1;
              stack.push_back(static_cast<int>(j));
            }
          }
      }
      HS_EXPECT_EQ(reached, lit);

      const auto lit_pixel = [](uint8_t value) { return value != 0; };
      HS_EXPECT_EQ(
          (pixels_without_lit_neighbor<W, H>(ref, cur, lit_pixel, lit_pixel)),
          size_t{0});
      HS_EXPECT_EQ(
          (pixels_without_lit_neighbor<W, H>(cur, ref, lit_pixel, lit_pixel)),
          size_t{0});
    }
  }
}

/** @brief Verifies a stroke primitive draws through a direct anti-alias sink. */
inline void test_ring_draw_accepts_direct_sink() {
  constexpr int W = 64, H = 32;
  hs_test::StubEffect fx(W, H);
  Filter::Screen::DirectAntiAliasSink<W, H> sink;
  {
    Canvas canvas(fx);
    sink.prepare(canvas);
    const math::Basis basis =
        math::make_basis(math::Quaternion(), math::Vector(0, 1, 0));
    auto shade = white_shader(1.0f);
    Plot::Ring::draw<W, H>(sink, canvas, Render::Ring(basis, 0.5f), shade);
  }
  fx.advance_display();

  HS_EXPECT_GT(count_lit_canvas(fx), size_t{0});
}

/**
 * @brief Checks positions, progress, arc length and indices on a closed ring.
 * @param points Samples from one Ring::sample call.
 * @param b Ring frame.
 * @param radius Ring radius in hemisphere units.
 * @param origin Phase origin in radians.
 * @param grid Denominator of the sample fraction.
 * @param tol Position tolerance.
 * @param arc_tol Arc-length tolerance.
 */
inline void expect_supplied_basis_samples(const Fragments &points,
                                          const math::Basis &b, float radius,
                                          float origin, int grid, float tol,
                                          float arc_tol) {
  HS_EXPECT_SIZE_OR_RETURN(points, static_cast<size_t>(grid + 1));
  const size_t close = points.size() - 1;
  const float circumference = math::TWO_PI_F * ring_arc_scale(radius);
  for (size_t i = 0; i < close; ++i) {
    HS_CONTEXT("radius (x100) / sample", int(radius * 100), int(i));
    const double fraction = double(i) / grid;
    HS_EXPECT_EQ(points[i].v2, static_cast<float>(i));
    HS_EXPECT_NEAR(points[i].v1, fraction * circumference, arc_tol);
    HS_EXPECT_NEAR(points[i].pos.length(), 1.0f, 1e-3f);
    HS_EXPECT_NEAR(double(points[i].v0), fraction, 1e-7);
    HS_EXPECT_VEC(points[i].pos,
                  ring_reference_point(b, radius, origin, fraction), tol);
    HS_EXPECT_LE(
        std::fabs(progress_gap(
            ring_reference_progress(b, origin, points[i].pos), fraction)),
        1e-4);
  }
  HS_EXPECT_EQ(points[close].v0, 1.0f);
  HS_EXPECT_NEAR(points[close].v1, circumference, arc_tol);
  HS_EXPECT_EQ(points[close].v2, static_cast<float>(grid));
  HS_EXPECT_VEC(points[close].pos, points[0].pos, 1e-6f);
}

/** @brief Both still samplers place progress s at the supplied-basis point
 *         below, at and above radius 1, with an asymmetric phase origin. */
inline void test_ring_samplers_follow_supplied_basis() {
  constexpr int W = 96, H = 48, N = 40;
  const math::Basis b = oblique_basis();
  for (float origin : {0.0f, 2.3f, -1.1f})
    for (float radius : {0.35f, 1.0f, 1.65f}) {
      ScratchScope scope(plot_arena());
      Fragments counted;
      counted.bind(plot_arena(), N + 2);
      Plot::Ring::sample(counted, Render::Ring(b, radius, origin), N);
      expect_supplied_basis_samples(counted, b, radius, origin, N, 2e-6f,
                                    1e-5f);

      Fragments grid;
      grid.bind(plot_arena(), W + 2);
      Plot::Ring::sample<W, H>(grid, Render::Ring(b, radius, origin));
      expect_supplied_basis_samples(grid, b, radius, origin, W, 2e-5f, 2e-3f);
    }
}

/** @brief Quarter-turn samples land on u, w, −u and −w about the supplied axis,
 *         starting from the phase origin, on both sides of the equator. */
inline void test_ring_quarter_turns_start_at_phase_origin() {
  const math::Basis b = oblique_basis();
  for (float radius : {0.5f, 1.5f}) {
    const float theta = radius * (math::PI_F / 2.0f);
    const math::Vector axis = b.v * cosf(theta);
    const float s = sinf(theta);
    struct Case {
      float origin;          ///< Phase origin.
      math::Vector turns[4]; ///< Expected tangent directions.
    };
    const Case cases[] = {{0.0f, {b.u, b.w, -b.u, -b.w}},
                          {math::PI_F / 2.0f, {b.w, -b.u, -b.w, b.u}}};
    for (const Case &c : cases) {
      HS_CONTEXT("radius (x100) / origin (x100)", int(radius * 100),
                 int(c.origin * 100));
      ScratchScope scope(plot_arena());
      Fragments points;
      points.bind(plot_arena(), 6);
      Plot::Ring::sample(points, Render::Ring(b, radius, c.origin), 4);
      HS_EXPECT_SIZE_OR_RETURN(points, size_t{5});
      for (int k = 0; k < 4; ++k)
        HS_EXPECT_VEC(points[k].pos, (axis + c.turns[k] * s).normalized(),
                      1e-6f);
    }
  }
}

/** @brief Collapsed rings at radius 0 and 2 sample only their axis point. */
inline void test_ring_collapsed_endpoints_sample_axis_point() {
  constexpr int W = 64, H = 32;
  const math::Basis b = oblique_basis();
  for (float radius : {0.0f, 2.0f}) {
    const math::Vector expected = radius == 0.0f ? b.v : -b.v;
    ScratchScope scope(plot_arena());
    Fragments counted;
    counted.bind(plot_arena(), 18);
    Plot::Ring::sample(counted, Render::Ring(b, radius, 0.8f), 16);
    Fragments grid;
    grid.bind(plot_arena(), W + 2);
    Plot::Ring::sample<W, H>(grid, Render::Ring(b, radius, 0.8f));
    HS_EXPECT_EQ(counted.size(), size_t{17});
    HS_EXPECT_GT(grid.size(), size_t{1});
    for (const Fragments *points : {&counted, &grid})
      for (const Fragment &f : *points) {
        HS_EXPECT_VEC(f.pos, expected, 1e-6f);
        HS_EXPECT_GE(f.v1, 0.0f);
      }
  }
}

} // namespace plot_scan_tests
} // namespace hs_test
