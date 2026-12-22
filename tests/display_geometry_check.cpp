/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#include "core/math/scalar_kernels.h"
#include "core/engine/engine.h"
#include "core/math/display_geometry.h"
#include "core/math/spherical_field.h"
#include "core/render/filter/pixel_feedback.h"
#include "core/render/filter/splat.h"
#include "core/render/plot.h"
#include "core/render/scan/column_basis.h"
#include "tests/test_fixture.h"
#include "tests/pole_geometry_test_util.h"
#include "tests/test_harness.h"

#include <array>
#include <cmath>

namespace {
constexpr int W = 96;
constexpr int H = 144;
using Geometry = math::DisplayGeometry<H>;

/**
 * @brief Calibrated latitude geometry preserves its endpoint mapping.
 */
void test_coordinates() {
  HS_CONTEXT("resolution", W, H);
  const math::LatitudeGeometry latitude(H);
  for (int y = 0; y < H; ++y) {
    const float phi = Geometry::row_to_phi(y);
    HS_EXPECT_EQ(latitude.row_to_phi(y), phi);
    HS_EXPECT_EQ(latitude.phi_to_row(phi), Geometry::phi_to_row(phi));
  }
  static_assert(!Geometry::HAS_NORTH_POLE && !Geometry::HAS_SOUTH_POLE);
  HS_EXPECT_GT(Geometry::NORTH_PHI, 0.0f);
  HS_EXPECT_LT(Geometry::SOUTH_PHI, math::PI_F);
  HS_EXPECT_NEAR(Geometry::NORTH_PHI + Geometry::SOUTH_PHI, math::PI_F, 1e-6f);
  for (float y : {0.0f, 0.25f, 31.75f, 71.5f, 142.75f, 143.0f}) {
    HS_EXPECT_NEAR(Geometry::phi_to_row(Geometry::row_to_phi(y)), y, 2e-5f);
    HS_EXPECT_NEAR(math::y_to_phi<H>(y), Geometry::row_to_phi(y), 1e-6f);
  }
  for (int y : {0, H - 1}) {
    const auto a = math::pixel_to_vector<W, H>(0, y);
    const auto b = math::pixel_to_vector<W, H>(W / 2, y);
    HS_EXPECT_GT(std::abs(a.x - b.x), 0.01f);
    HS_EXPECT_NEAR(a.y, b.y, 1e-6f);
    HS_EXPECT_NEAR((math::TrigLUT<W, H>::cos_phi[y]),
                   std::cos(Geometry::row_to_phi(y)), 1e-6f);
  }
  const math::LatitudeGeometry ASYMMETRIC(H, 0.1f, math::PI_F - 0.2f);
  HS_EXPECT_NEAR(ASYMMETRIC.row_to_phi(0), 0.1f, 1e-6f);
  HS_EXPECT_NEAR(ASYMMETRIC.row_to_phi(H - 1), math::PI_F - 0.2f, 1e-6f);
  HS_EXPECT_LT(ASYMMETRIC.phi_to_row(0), 0.0f);
  HS_EXPECT_GT(ASYMMETRIC.phi_to_row(math::PI_F), H - 1.0f);
  for (float y : {0.0f, 0.25f, 72.5f, 143.0f})
    HS_EXPECT_NEAR(ASYMMETRIC.phi_to_row(ASYMMETRIC.row_to_phi(y)), y, 2e-5f);
}

/**
 * @brief Pole crossing reflects the row and advances longitude by a half
 * turn.
 */
void test_pole_crossing() {
  for (float y : {-0.25f, H - 0.75f}) {
    float x = 7.0f;
    HS_EXPECT_TRUE(!(math::pole_wrap<W, H>(x, y)));
    HS_EXPECT_NEAR(x, 7.0f, 1e-6f);
  }
  for (float pole : {Geometry::NORTH_POLE_ROW, Geometry::SOUTH_POLE_ROW}) {
    const float destination = pole < 0 ? 2.25f : H - 3.25f;
    float y = 2.0f * pole - destination;
    float x = 7.0f;
    HS_EXPECT_TRUE((math::pole_wrap<W, H>(x, y)));
    HS_EXPECT_NEAR(y, destination, 3e-5f);
    HS_EXPECT_NEAR(x, 7.0f + W / 2, 1e-6f);
  }
}

/** @brief Field sampling reflects beyond each pole and returns outside values in the unlit cap. */
void test_field_pole_crossing() {
  constexpr hs::SphericalFieldLayout<W, H> LAYOUT(1);
  constexpr float X = 7.5f;
  constexpr float OUTSIDE = -1.0f;
  const auto load = [](int x, int y) { return y * 100 + x; };
  std::array<Pixel, W * H> source;
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      const int value = load(x, y);
      source[y * W + x] = Pixel(value, value + 1, value + 2);
    }
  const auto sample = [&](float y, float scalar, float red, float green,
                          float blue) {
    const float poles[LAYOUT.POLE_STORAGE_COUNT]{};
    const float value = LAYOUT.sample_bilinear(
        X, y, poles, OUTSIDE, load,
        [](float a, float b, float c, float d, float fx, float fy) {
          return std::lerp(std::lerp(a, b, fx), std::lerp(c, d, fx), fy);
        });
    const Pixel rgb_poles[LAYOUT.POLE_STORAGE_COUNT]{};
    float r, g, b;
    LAYOUT.sample_bilinear_rgb(source.data(), rgb_poles, X, y, r, g, b);
    HS_EXPECT_NEAR(value, scalar, 0.01f);
    HS_EXPECT_NEAR(r, red, 0.01f);
    HS_EXPECT_NEAR(g, green, 0.01f);
    HS_EXPECT_NEAR(b, blue, 0.01f);
  };
  for (float pole : {Geometry::NORTH_POLE_ROW, Geometry::SOUTH_POLE_ROW}) {
    const float destination = pole < 0 ? 2.25f : H - 3.25f;
    const float expected = destination * 100 + X + W / 2;
    sample(2.0f * pole - destination, expected, expected, expected + 1,
           expected + 2);
    sample(pole < 0 ? -1.25f : H + 0.25f, OUTSIDE, 0, 0, 0);
  }
}

/** @brief Splats adjacent to the calibrated endpoint rings retain coverage. */
void test_splat_coverage() {
  Filter::Screen::AntiAlias<W, H> aa;
  for (float y : {-1.25f, -0.75f, -0.5f, -0.25f, 0.0f, H - 1.0f, H - 0.75f,
                  H - 0.5f, H - 0.25f, H + 0.25f}) {
    float energy = 0;
    aa.plot(12.25f, y, Pixel(100, 100, 100), 0.0f, 1.0f,
            [&](float, float row, const Pixel &, float, float alpha) {
              HS_EXPECT_GE(row, 0.0f);
              HS_EXPECT_LT(row, static_cast<float>(H));
              energy += alpha;
            });
    float expected = 0;
    if (y > -1.0f && y < 0.0f)
      expected = math::quintic_kernel(y + 1.0f);
    else if (y >= 0.0f && y <= H - 1.0f)
      expected = 1;
    else if (y > H - 1.0f && y < H)
      expected = 1.0f - math::quintic_kernel(y - (H - 1));
    HS_EXPECT_NEAR(energy, expected, 1e-6f);
  }
}

/** @brief The blur's energy follows the calibrated endpoint rings. */
void test_blur_coverage() {
  for (float factor : {0.0f, 0.5f, 1.0f}) {
    Filter::Screen::Blur<W, H> blur(factor);
    for (float y : {-2.0f, -1.25f, -1.0f, -0.75f, -0.25f, 0.0f, 0.75f, 2.0f}) {
      const int center = static_cast<int>(std::round(y));
      const float expected = center < -1    ? 0.0f
                             : center == -1 ? factor * 0.25f
                             : center == 0  ? 1.0f - factor * 0.25f
                                            : 1.0f;
      for (float row : {y, H - 1.0f - y}) {
        float energy = 0;
        blur.plot(12.25f, row, Pixel(100, 100, 100), 0.0f, 1.0f,
                  [&](float, float tap_row, const Pixel &, float, float alpha) {
                    HS_EXPECT_GE(tap_row, 0.0f);
                    HS_EXPECT_LT(tap_row, static_cast<float>(H));
                    energy += alpha;
                  });
        HS_EXPECT_NEAR(energy, expected, 1e-6f);
      }
    }
  }
}

/** @brief Rendering honours the requested polar endpoints. */
void test_render_caps() {
  {
    constexpr int DEVICE_H = 20;
    hs_test::StubEffect effect(W, DEVICE_H);
    Canvas canvas(effect);
    HS_EXPECT_EQ(Plot::SweptEdgeCull<W>::top_of<DEVICE_H>(canvas), 1.0f);
  }
  HS_EXPECT_EQ(
      (hs_test::pole_geometry::plot_stroke<W, H>(Geometry::NORTH_PHI * 0.5f)),
      0);
  HS_EXPECT_EQ((hs_test::pole_geometry::plot_stroke<W, H>(
                   (Geometry::SOUTH_PHI + math::PI_F) * 0.5f)),
               0);
  HS_EXPECT_GT(
      (hs_test::pole_geometry::plot_stroke<W, H>(Geometry::row_to_phi(2.0f))),
      0);
  HS_EXPECT_GT((hs_test::pole_geometry::plot_stroke<W, H>(
                   Geometry::row_to_phi(H - 3.0f))),
               0);
  const auto north = SDF::phi_bounds_to_rows<H>(0, Geometry::NORTH_PHI * 0.5f);
  const auto south = SDF::phi_bounds_to_rows<H>(
      (Geometry::SOUTH_PHI + math::PI_F) * 0.5f, math::PI_F);
  HS_EXPECT_GT(north.y_min, north.y_max);
  HS_EXPECT_GT(south.y_min, south.y_max);
  const float cap = Geometry::NORTH_PHI;
  const auto swept_north = Scan::swept_rows<H>(north, cap);
  const auto swept_south = Scan::swept_rows<H>(south, cap);
  HS_EXPECT_EQ(swept_north.y_min, 0);
  HS_EXPECT_GE(swept_north.y_max, 0);
  HS_EXPECT_LE(swept_south.y_min, H - 1);
  HS_EXPECT_EQ(swept_south.y_max, H - 1);
  const auto band = SDF::phi_bounds_to_rows<H>(Geometry::row_to_phi(10.25f),
                                               Geometry::row_to_phi(12.75f));
  HS_EXPECT_EQ(band.y_min, 10);
  HS_EXPECT_EQ(band.y_max, 13);
}

/**
 * @brief Feedback distinguishes true pole rows from calibrated endpoint
 * rings.
 */
void test_feedback_endpoint_rings() {
  HS_CONTEXT("resolution", W, H);
  static_assert(hs::SphericalFieldLayout<W, H>::POLE_COUNT == 0);
  for (int row : {0, H - 1}) {
    hs_test::pole_geometry::check_feedback_ring_centroid<W, H>(row);
    for (float alpha : {0.5f, 1.0f})
      hs_test::pole_geometry::check_feedback_ring_centroid<W, H>(row, 0, 1,
                                                                 alpha);
  }
}

} // namespace

int main() {
  if (!hs_test::require_ci_smoke_frames())
    return 1;
  hs_test::ModuleFixture fixture("physical display geometry");
  test_coordinates();
  test_pole_crossing();
  test_field_pole_crossing();
  test_splat_coverage();
  test_blur_coverage();
  test_feedback_endpoint_rings();
  hs_test::pole_geometry::check_feedback_device_budget<W, H>();
  test_render_caps();
  return fixture.result() ? 1 : 0;
}
