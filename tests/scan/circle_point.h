/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Circle point test cases and fixtures. */

#include <iterator>
#include <utility>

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

/** @brief Every scan tail preserves shader output and multiplies coverage once. */
inline void test_scan_epilogue_contract() {
  constexpr int W = 96, H = 48;
  const ScopedPoleLod lod(0.0f);
  const Pixel COLOR(45000, 17000, 32000);
  constexpr float OPACITY = 0.37f;
  const auto basis = math::make_basis(math::Quaternion(), math::X_AXIS);
  SDF::Ring ring(Render::Ring(basis, 1.0f), 0.18f);
  float knots[9]{};
  SDF::DistortedRing distorted(Render::Ring(basis, 1.0f), 0.18f, knots, 8,
                               nullptr);
  const int8_t SLOTS[1] = {0};
  Scan::DistortedRingStack::CandidateTable<W, H> stack_table;
  math::Vector vertices[4];
  const uint16_t INDICES[4] = {0, 1, 2, 3};
  for (int i = 0; i < 4; ++i) {
    const float angle = i * math::PI_F * 0.5f;
    vertices[i] = (basis.v * cosf(0.7f) +
                   (basis.u * cosf(angle) + basis.w * sinf(angle)) * sinf(0.7f))
                      .normalized();
  }
  enum class Path { RING, SOLID_FACE, FACE, RING_STACK, RING_GROUP };
  constexpr std::pair<Path, const char *> PATHS[] = {
      {Path::RING, "ring"},
      {Path::SOLID_FACE, "solid face"},
      {Path::FACE, "face"},
      {Path::RING_STACK, "ring stack"},
      {Path::RING_GROUP, "ring group"}};
  for (const auto &[path, label] : PATHS) {
    HS_CONTEXT(label);
    StubEffect effect(W, H);
    EpilogueCapture capture;
    std::vector<EpilogueCapture::Point> expected;
    size_t shaded = 0;
    {
      Canvas canvas(effect);
      SDF::FaceScratchBuffer scratch;
      SDF::PreparedFace face(vertices, INDICES, scratch,
                             math::LatitudeGeometry(H), H, &canvas.clip(),
                             nullptr, SDF::BOUNDS_MARGIN);
      const auto face_coverage = [&](const math::Vector &point) {
        const float d = SDF::distance_of(face, point).dist;
        return Scan::solid_coverage(d, math::TWO_PI_F / W);
      };
      auto shader = [&](const math::Vector &point, Fragment &fragment) {
        HS_EXPECT_PIXEL(fragment.color.color, 0, 0, 0);
        HS_EXPECT_EQ(fragment.color.alpha, 0.0f);
        HS_EXPECT_EQ(fragment.age, 0.0f);
        const size_t variant = shaded++ % 3;
        if (variant == 0)
          return;
        fragment.color =
            Color4(COLOR, variant == 1 ? Scan::MIN_ALPHA : OPACITY);
        fragment.age = 7.0f;
        if (variant == 2) {
          const float coverage =
              path == Path::FACE ? face_coverage(point) : fragment.v2;
          expected.push_back({0, 0, COLOR, 7.0f, OPACITY * coverage});
        }
      };
      if (path == Path::RING)
        Scan::rasterize<W, H, false>(capture, canvas, ring, shader);
      else if (path == Path::SOLID_FACE)
        Scan::rasterize_solid<W, H>(capture, canvas, face,
                                    Color4(COLOR, OPACITY));
      else if (path == Path::FACE)
        Scan::rasterize_face<W, H>(capture, canvas, face, shader);
      else if (path == Path::RING_STACK)
        Scan::DistortedRingStack::draw<W, H>(
            capture, canvas, 1, &distorted, SLOTS, 1, stack_table,
            [&](int, const math::Vector &point, Fragment &fragment) {
              shader(point, fragment);
            });
      else
        Scan::RingGroup::draw<W, H>(
            capture, canvas, &ring, 1,
            [&](int, const math::Vector &point, Fragment &fragment) {
              shader(point, fragment);
            });
      if (path == Path::SOLID_FACE) {
        EpilogueCapture reference;
        Scan::rasterize<W, H, false>(
            reference, canvas, face,
            [&](const math::Vector &, Fragment &fragment) {
              fragment.color = Color4(COLOR, OPACITY);
            });
        expected = std::move(reference.points);
      }
    }
    effect.advance_display();
    HS_EXPECT_GT(capture.points.size(), size_t{20});
    HS_EXPECT_EQ(capture.points.size(), expected.size());
    for (size_t index = 0;
         index < std::min(capture.points.size(), expected.size()); ++index) {
      const auto &actual = capture.points[index];
      const auto &want = expected[index];
      if (path == Path::SOLID_FACE) {
        HS_EXPECT_EQ(actual.x, want.x);
        HS_EXPECT_EQ(actual.y, want.y);
      }
      HS_EXPECT_PIXEL(actual.color, want.color.r, want.color.g, want.color.b);
      HS_EXPECT_EQ(actual.age, want.age);
      HS_EXPECT_NEAR(actual.alpha, want.alpha, 1e-5f);
    }
  }
}

// A ScanRef erases only pipelines whose world stages leave points unmoved.
static_assert(Scan::leaves_world_unmoved<Pipeline<96, 48>>);
static_assert(!Scan::leaves_world_unmoved<
              Pipeline<96, 48, Filter::World::Replicate<96>>>);
static_assert(!Scan::leaves_world_unmoved<PipelineRef>);
static_assert(Scan::leaves_world_unmoved<Scan::ScanRef>);
static_assert(std::is_constructible_v<Scan::ScanRef, Pipeline<96, 48> &>);
static_assert(!std::is_constructible_v<
              Scan::ScanRef, Pipeline<96, 48, Filter::World::Replicate<96>> &>);
static_assert(!std::is_constructible_v<Scan::ScanRef, PipelineRef &>);

/** @brief Replicated solid source pixels survive destination-band clipping. */
inline void test_replicated_clip_matches_full_frame() {
  constexpr int W = 96, H = 48;
  const Color4 COLOR(Pixel(50000, 30000, 10000), 0.8f);
  const math::Vector NORMAL(0, 0, -1);
  const math::Basis basis = math::make_basis(math::Quaternion(), NORMAL);
  constexpr std::pair<int, int> BANDS[] = {
      {0, W},     {0, W / 2},         {W / 2, W},
      {0, W / 3}, {W / 3, 2 * W / 3}, {2 * W / 3, W}};
  for (int count : {2, 3}) {
    std::vector<Pixel> expected(W * H);
    for (size_t band = 0; band < std::size(BANDS); ++band) {
      const auto [x0, x1] = BANDS[band];
      StubEffect effect(W, H);
      effect.set_margin(0);
      effect.set_clip(0, H, x0, x1);
      Pipeline<W, H, Filter::World::Replicate<W>> pipeline(count);
      {
        Canvas canvas(effect);
        SDF::PlanarPolygon shape(Render::Polygon(basis, 0.2f, 5));
        Scan::rasterize_solid<W, H>(pipeline, canvas, shape, COLOR);
      }
      effect.advance_display();
      int lit = 0;
      for (int y = 0; y < H; ++y) {
        for (int x = 0; x < W; ++x) {
          const Pixel actual = effect.get_pixel(x, y);
          if (band == 0) {
            expected[y * W + x] = actual;
            if (x < W / 2 && !is_black(actual))
              ++lit;
          } else {
            const Pixel want =
                x >= x0 && x < x1 ? expected[y * W + x] : Pixel(0, 0, 0);
            HS_EXPECT_PIXEL(actual, want.r, want.g, want.b);
          }
        }
      }
      if (band == 0)
        HS_EXPECT_GT(lit, 0);
    }
  }
}

} // namespace hs_test::scan_tests
