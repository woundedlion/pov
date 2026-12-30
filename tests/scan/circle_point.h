/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Circle point test cases and fixtures. */

#include "tests/scan/context.h"

namespace hs_test::scan_tests {

// ============================================================================
// Circle/Point cap drawing
//
// A radius-0 SDF::Ring draws a spherical cap of angular radius `thickness`
// centred on the basis axis, with quintic coverage from 1 at the centre to 0 at
// the rim.
// ============================================================================

/**
 * @brief Analytic coverage of a radius-0 ring at one direction.
 * @param v Unit direction of the pixel centre.
 * @param axis Cap centre (the ring's basis axis).
 * @param thickness Cap angular radius in radians.
 * @return Stroke coverage in [0, 1]; 0 at or beyond the rim.
 * @details Uses double-precision trigonometry and the analytic quintic.
 */
inline float cap_coverage(const math::Vector &v, const math::Vector &axis,
                          float thickness) {
  if (thickness <= 0.0f)
    return 0.0f;
  const double d = static_cast<double>(v.x) * axis.x +
                   static_cast<double>(v.y) * axis.y +
                   static_cast<double>(v.z) * axis.z;
  const double angle = std::acos(std::clamp(d, -1.0, 1.0));
  const double t = std::clamp(1.0 - angle / thickness, 0.0, 1.0);
  return static_cast<float>(t * t * t * (10.0 + t * (6.0 * t - 15.0)));
}

/**
 * @brief Verifies Point::draw paints exactly the analytic spherical cap.
 * @details Pole-centred, equatorial and oblique axes each reproduce cap_coverage
 * per pixel: every direction with coverage above 0.02 lit, every uncovered one
 * black, and the plotted channel proportional to the coverage.
 */
inline void test_point_draws_the_analytic_cap() {
  constexpr int W = 96, H = 64;
  constexpr uint16_t LEVEL = 60000;
  constexpr float THICKNESS = 0.35f;
  math::TrigLUT<W, H>::init();

  const math::Vector axes[] = {math::Y_AXIS, math::Vector(1.0f, 0.0f, 0.0f),
                               math::Vector(0.3f, -0.6f, 0.74f).normalized()};
  for (const math::Vector &axis : axes) {
    const auto frame = render_stub_frame<W, H>([&](auto &pipe, Canvas &c) {
      Scan::Point::draw<W, H>(
          pipe, c, axis, THICKNESS, [](const math::Vector &, Fragment &f) {
            f.color = Color4(Pixel(LEVEL, LEVEL, LEVEL), 1.0f);
          });
    });

    const math::Basis basis = math::make_basis(math::Quaternion(), axis);
    size_t covered = 0;
    float worst_value_error = 0.0f;
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x) {
        const math::Vector v = math::pixel_to_vector<W, H>(x, y);
        const float coverage = cap_coverage(v, basis.v, THICKNESS);
        const bool is_lit = !is_black(frame[y * W + x]);
        if (coverage > 0.0f)
          ++covered;
        // Coverage 0 is a hard cut in the shape, so an outside pixel is black.
        if (coverage == 0.0f)
          HS_EXPECT_FALSE(is_lit);
        // Inside the cut, the plotted channel is the level scaled by coverage.
        if (coverage > 0.02f) {
          HS_EXPECT_TRUE(is_lit);
          const float want = static_cast<float>(LEVEL) * coverage;
          worst_value_error = std::max(
              worst_value_error,
              std::fabs(static_cast<float>(frame[y * W + x].r) - want));
        }
      }
    HS_EXPECT_GT(covered, (size_t)0);
    HS_EXPECT_GT(count_lit(frame), size_t{0});
    // 60000 * max(quintic derivative) * acos error / thickness, plus rounding.
    HS_EXPECT_LT(worst_value_error, 18.0f);
  }
}

/** @brief Disabling point azimuth preserves coverage for both shader signatures. */
inline void test_point_optional_azimuth() {
  constexpr int W = 96, H = 64;
  const auto render = [&](bool uv, bool timed) {
    bool saw_azimuth = false;
    const auto frame = render_stub_frame<W, H>([&](auto &pipe, Canvas &canvas) {
      auto shade = [&](const math::Vector &, Fragment &f) {
        saw_azimuth |= f.v0 != 0.0f;
        f.color = Color4(Pixel(60000, 60000, 60000), f.v2);
      };
      auto draw = [&](auto shader) {
        if (uv)
          Scan::Point::draw<W, H>(pipe, canvas, math::X_AXIS, 0.3f, shader);
        else
          Scan::Point::draw<W, H, false>(pipe, canvas, math::X_AXIS, 0.3f,
                                         shader);
      };
      if (timed)
        draw([&](const math::Vector &p, Fragment &f, float) { shade(p, f); });
      else
        draw(shade);
    });
    HS_EXPECT_EQ(saw_azimuth, uv);
    return frame;
  };
  for (bool timed : {false, true}) {
    const auto reference = render(true, timed);
    HS_EXPECT_GT(count_lit(reference), size_t{0});
    HS_EXPECT_TRUE(render(false, timed) == reference);
  }
}

/**
 * @brief Verifies a pole-centred cap really exercises the full-row-scan regime.
 * @details Point::draw at +Y builds a ring whose axis has no horizontal
 * projection, so get_horizontal_intervals refuses every row.
 */
inline void test_pole_centred_cap_takes_the_full_row_scan() {
  constexpr int W = 96, H = 64;
  math::TrigLUT<W, H>::init();
  const math::Basis pole = math::make_basis(math::Quaternion(), math::Y_AXIS);
  const SDF::Ring degenerate(Render::Ring(pole, 0.0f), 0.35f);

  const auto rows = degenerate.get_vertical_bounds<H>();
  HS_EXPECT_EQ(rows.y_min, 0);
  HS_EXPECT_GT(rows.y_max, 0);
  int full_scan_rows = 0;
  for (int y = rows.y_min; y <= rows.y_max; ++y)
    if (degenerate.needs_full_row_scan(math::TrigLUT<W, H>::sin_phi[y]))
      ++full_scan_rows;
  HS_EXPECT_EQ(full_scan_rows, rows.y_max - rows.y_min + 1);

  // An equatorial cap of the same size answers with intervals on every row.
  const math::Basis equator =
      math::make_basis(math::Quaternion(), math::Vector(1.0f, 0.0f, 0.0f));
  const SDF::Ring ordinary(Render::Ring(equator, 0.0f), 0.35f);
  const auto eq_rows = ordinary.get_vertical_bounds<H>();
  int interval_rows = 0;
  for (int y = eq_rows.y_min; y <= eq_rows.y_max; ++y)
    if (!ordinary.needs_full_row_scan(math::TrigLUT<W, H>::sin_phi[y]))
      ++interval_rows;
  HS_EXPECT_EQ(interval_rows, eq_rows.y_max - eq_rows.y_min + 1);
}

/** @brief Circle and point scans retain exact pixel centers. */
inline void test_circle_and_point_keep_exact_pixel_centers() {
  constexpr int W = 96, H = 64;
  math::TrigLUT<W, H>::init();
  for (int y : {1, 17, 31, 48, 62})
    for (int x : {1, 7, 13, 23, 47, 71, 95})
      for (bool circle : {false, true}) {
        const auto center = math::pixel_to_vector<W, H>(x, y);
        const auto basis = math::make_basis(math::Quaternion(), center);
        const auto frame =
            render_stub_frame<W, H>([&](auto &pipe, Canvas &canvas) {
              if (circle)
                Scan::Circle::draw<W, H>(pipe, canvas, basis, 0.2f,
                                         shade_near_white);
              else
                Scan::Point::draw<W, H>(pipe, canvas, center, 0.3f,
                                        shade_near_white);
            });
        HS_EXPECT_GT(frame[y * W + x].r, 59900);
      }
}

/**
 * @brief Verifies the Circle and Point wrappers are their documented rings.
 * @details Circle is a radius-0 ring whose stroke half-width is radius * pi/2;
 * Point is a radius-0 ring of the given thickness. Both rasterize
 * bit-identically to that ring.
 */
inline void test_circle_and_point_match_their_rings() {
  constexpr int W = 96, H = 64;
  auto shader = [](const math::Vector &p, Fragment &f) {
    // Position-dependent so a mismatched basis or phase shows up as color, not
    // only as coverage.
    f.color =
        Color4(Pixel(static_cast<uint16_t>(30000.0f + 20000.0f * p.x),
                     static_cast<uint16_t>(30000.0f + 20000.0f * p.y), 50000),
               1.0f);
  };

  const math::Basis basis =
      math::make_basis(math::Quaternion(), math::Vector(0.2f, 0.8f, -0.5f));
  const auto circle_frame =
      render_stub_frame<W, H>([&](auto &pipe, Canvas &canvas) {
        Scan::Circle::draw<W, H>(pipe, canvas, basis, 0.4f, shader);
      });
  const auto ring_frame =
      render_stub_frame<W, H>([&](auto &pipe, Canvas &canvas) {
        Scan::Ring::draw<W, H>(pipe, canvas, Render::Ring(basis, 0.0f),
                               0.4f * math::PI_F / 2, shader);
      });
  HS_EXPECT_GT(expect_frames_within("circle", circle_frame, ring_frame, 0), 0);
  const math::Vector CENTER(-0.4f, 0.5f, 0.766f);
  const auto point_frame =
      render_stub_frame<W, H>([&](auto &pipe, Canvas &canvas) {
        Scan::Point::draw<W, H>(pipe, canvas, CENTER, 0.3f, shader);
      });
  const auto point_ring_frame =
      render_stub_frame<W, H>([&](auto &pipe, Canvas &canvas) {
        const auto point_basis = math::make_basis(math::Quaternion(), CENTER);
        Scan::Ring::draw<W, H>(pipe, canvas, Render::Ring(point_basis, 0.0f),
                               0.3f, shader);
      });
  HS_EXPECT_GT(expect_frames_within("point", point_frame, point_ring_frame, 0),
               0);
}

/**
 * @brief Verifies a Circle's painted extent tracks its radius argument.
 * @details radius maps to a cap of angular half-width radius * pi/2, so the
 * lit area grows with radius and the farthest lit direction sits at that angle.
 */
inline void test_circle_extent_follows_its_radius() {
  constexpr int W = 96, H = 64;
  const math::Basis basis =
      math::make_basis(math::Quaternion(), math::Vector(0.0f, 0.0f, 1.0f));
  size_t previous_lit = 0;
  for (float radius : {0.15f, 0.3f, 0.6f}) {
    const auto frame = render_stub_frame<W, H>([&](auto &pipe, Canvas &c) {
      Scan::Circle::draw<W, H>(pipe, c, basis, radius, shade_near_white);
    });

    const float rim = radius * (math::PI_F / 2.0f);
    const size_t lit = count_lit(frame);
    float widest = 0.0f;
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x)
        if (!is_black(frame[y * W + x])) {
          const math::Vector v = math::pixel_to_vector<W, H>(x, y);
          widest = std::max(widest, math::fast_acos(hs::clamp(
                                        math::dot(v, basis.v), -1.0f, 1.0f)));
        }
    HS_EXPECT_GT(lit, previous_lit);
    // No lit pixel past the rim, and the cap is sampled close enough to it
    // that the widest lit direction is within two rows of the rim.
    HS_EXPECT_LT(widest, rim);
    HS_EXPECT_GT(widest, rim - 2.0f * (math::RADIANS_PER_ROW<H>));
    previous_lit = lit;
  }
}

} // namespace hs_test::scan_tests
