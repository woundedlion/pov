/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file runtime_display_geometry_check.cpp
 * @brief Runtime display-geometry and AshCloud runtime-camera checks. */
#include "core/engine/engine.h"
#include "core/render/filter/screen_blur.h"
#include "core/render/filter/world_trails.h"
#include "core/render/plot/mesh.h"
#include "core/math/spherical_field.h"
#include "tests/composed_effect/ashcloud_shared_color.h"
#include "tests/filter/feedback_white_box.h"
#include "tests/pixel_test_util.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "tests/pole_geometry_test_util.h"
#include <cmath>
#include <cstdio>
#include <limits>
#include <string_view>
#include <utility>
#include <vector>

namespace {
/**
 * @brief Checks sampling and feedback at the display's latitude limits.
 * @tparam W Canvas width in columns.
 * @tparam H Canvas height in rows.
 * @param north Expected first-row polar angle in radians.
 * @param south Expected last-row polar angle in radians.
 */
template <int W, int H> void check_geometry(float north, float south) {
  HS_CONTEXT("resolution", W, H);
  HS_CONTEXT("caps-milliradians", static_cast<int>(north * 1000),
             static_cast<int>(south * 1000));
  using Geometry = math::DisplayGeometry<H>;
  using Field = hs::SphericalFieldLayout<W, H>;
  math::init_geometry_luts<W, H>();
  hs_test::pole_geometry::check_latitude_parity<H>();
  HS_EXPECT_NEAR(math::y_to_phi<H>(0), north, 1e-6f);
  HS_EXPECT_NEAR(math::y_to_phi<H>(H - 1), south, 1e-6f);
  HS_EXPECT_NEAR(math::RADIANS_PER_ROW<H>, (south - north) / (H - 1), 1e-6f);
  HS_EXPECT_EQ(Field::HAS_NORTH_POLE, north == 0.0f);
  HS_EXPECT_EQ(Field::HAS_SOUTH_POLE, south == math::PI_F);
  using Feedback = Filter::Pixel::Feedback<W, H>;
  static_assert(HS_RUNTIME_DISPLAY_GEOMETRY);
  {
    constexpr size_t BYTES =
        Feedback::STORAGE_BYTES +
        Feedback::STORAGE_ALLOCATIONS * alignof(std::max_align_t);
    ScratchScope scope(persistent_arena);
    const size_t start = persistent_arena.get_offset();
    ::Feedback::Style style{};
    Feedback filter(style);
    filter.init_storage(persistent_arena);
    HS_EXPECT_LE(persistent_arena.get_offset() - start, BYTES);
  }
  const Field FIELD(4);
  for (int row : {0, H - 1}) {
    const bool pole = row == 0 ? Field::HAS_NORTH_POLE : Field::HAS_SOUTH_POLE;
    if (!pole)
      for (float alpha : {0.5f, 1.0f})
        hs_test::pole_geometry::check_feedback_ring_centroid<W, H>(row, 0, 1,
                                                                   alpha);
  }
  const float POLES[Field::POLE_STORAGE_COUNT] = {30.0f, 40.0f};
  for (int row : {0, H - 1}) {
    const float phi = row == 0 ? north : south;
    const bool pole = row == 0 ? Field::HAS_NORTH_POLE : Field::HAS_SOUTH_POLE;
    const auto point = math::pixel_to_vector<W, H>(0, row);
    HS_EXPECT_NEAR(point.y, std::cos(phi), 1e-6f);
    HS_EXPECT_NEAR(point.x, std::sin(phi), 1e-6f);
    HS_EXPECT_NEAR(Geometry::phi_to_row(phi), static_cast<float>(row), 3e-5f);
    const float sampled = FIELD.sample_bilinear(
        3.0f, static_cast<float>(row), POLES, 0.0f,
        [](int, int) { return 10.0f; },
        [](float a, float, float, float, float, float) { return a; });
    const float expected_pole =
        row == 0 || !Field::HAS_NORTH_POLE ? 30.0f : 40.0f;
    HS_EXPECT_NEAR(sampled, pole ? expected_pole : 10.0f, 1e-6f);
    const auto taps =
        Filter::Screen::splat_taps<W, H>(3.5f, row == 0 ? -0.5f : H - 0.5f);
    HS_EXPECT_NEAR(taps.v00 + taps.v10 + taps.v01 + taps.v11,
                   pole ? 1.0f : 0.5f, 1e-6f);
    Filter::Screen::Blur<W, H> blur(1.0f);
    float energy = 0.0f;
    blur.plot(3.0f, static_cast<float>(row), Pixel(1, 1, 1), 0.0f, 1.0f,
              [&](float, float, const Pixel &, float, float alpha) {
                energy += alpha;
              });
    HS_EXPECT_NEAR(energy, pole ? 1.0f : 0.75f, 1e-6f);
  }
  size_t lit = 0, lit_north = 0, lit_south = 0;
  hs_test::pole_geometry::check_feedback_device_budget<W, H>(
      [&](const auto &feedback) {
        lit = hs_test::count_lit_region<W, H>(feedback);
        lit_north = hs_test::count_lit_region(feedback, W, 1);
        lit_south = lit - hs_test::count_lit_region(feedback, W, H - 1);
      });
  HS_EXPECT_GT(lit, size_t{0});
  if (!Field::HAS_NORTH_POLE)
    HS_EXPECT_GT(lit_north, size_t{0});
  if (!Field::HAS_SOUTH_POLE)
    HS_EXPECT_GT(lit_south, size_t{0});
}

/** @brief Off-screen polar edges retain their world trail samples. */
void check_polar_edge_history() {
  constexpr int W = 288, H = 144;
  HS_EXPECT_TRUE(
      math::set_display_geometry(0.25f * math::PI_F, 0.75f * math::PI_F));
  math::init_geometry_luts<W, H>();
  using Trails = Filter::World::Trails<64>;
  using Orient = Filter::World::Orient;
  using AA = Filter::Screen::AntiAlias<W, H>;
  ScratchScope storage(persistent_arena);
  math::Orientation<> orientation;
  Pipeline<W, H, Trails, Orient, AA> pipeline{Trails(8), Orient(orientation),
                                              AA()};
  pipeline.init_storage(persistent_arena);
  hs_test::StubEffect effect(W, H);
  Canvas canvas(effect);
  ScratchScope scratch(scratch_arena_b);
  ArenaVector<Plot::Mesh::Edge> edges(scratch_arena_b, 1);
  edges.push_back({0, 1});
  const math::Vector vertices[] = {{sinf(0.3f), cosf(0.3f), 0.0f},
                                   {sinf(0.4f), cosf(0.4f), 0.0f}};
  const auto shader = [](const math::Vector &, Fragment &f, float) {
    f.color = Color4(Pixel(65535, 0, 0), 1.0f);
  };
  Plot::Mesh::draw_columns<W, H>(pipeline, canvas,
                                 Plot::Mesh::VertexSpan{vertices}, edges,
                                 shader, {}, 0.0f);
  const auto steps =
      std::lround(0.1f * math::ROWS_PER_RADIAN<H> / Plot::SCREEN_STEP_PX);
  HS_EXPECT_EQ(pipeline.get<Trails>().records(),
               static_cast<uint32_t>(steps + 1));
}

/** @brief Pullback orientation preserves the directly rotated star's fringe. */
void check_pulled_star_fringe() {
  constexpr int W = 288, H = 144;
  HS_EXPECT_TRUE(
      math::set_display_geometry(0.25f * math::PI_F, 0.75f * math::PI_F));
  math::init_geometry_luts<W, H>();
  const math::Basis basis{math::Y_AXIS, math::X_AXIS, -math::Z_AXIS};
  const math::Quaternion turn(0.0f, 0.0f, 1.0f, 0.0f);
  math::Orientation<> pose(turn);
  Pipeline<W, H, Filter::World::Orient> oriented(pose);
  Pipeline<W, H> plain;
  const auto draw = [&](auto &pipeline, const math::Basis &frame) {
    hs_test::StubEffect effect(W, H);
    {
      Canvas canvas(effect);
      Scan::Star::draw_solid<W, H>(pipeline, canvas,
                                   Render::Star(frame, 0.205f, 5),
                                   Color4(Pixel(50000, 0, 0), 1.0f));
    }
    effect.advance_display();
    std::vector<Pixel> pixels;
    hs_test::capture_frame<W, H>(effect, pixels);
    return pixels;
  };
  const auto direct = draw(plain, math::rotate(basis, turn));
  const auto pulled = draw(oriented, basis);
  HS_EXPECT_GT(direct[41 * W + W / 2].r, 0);
  for (size_t i = 0; i < direct.size(); ++i)
    if (direct[i].r)
      HS_EXPECT_GT(pulled[i].r, 0);
}

/** @brief Runs the runtime display geometry checks.
 * @return Zero on success, nonzero on failure. */
int run_runtime_display_geometry() {
  if (!hs_test::require_ci_smoke_frames())
    return 1;
  hs_test::ModuleFixture fixture("runtime display geometry");
  HS_RUN((check_geometry<96, 48>), 0.0f, math::PI_F);
  for (const auto endpoints :
       {std::pair{0.02f, 0.98f}, std::pair{0.0f, 0.8f}, std::pair{0.2f, 1.0f},
        std::pair{0.25f, 0.75f}, std::pair{0.0f, 1.0f}}) {
    const float north = endpoints.first * math::PI_F;
    const float south = endpoints.second * math::PI_F;
    HS_EXPECT_TRUE(math::set_display_geometry(north, south));
    HS_RUN((check_geometry<96, 48>), north, south);
    HS_RUN((check_geometry<288, 144>), north, south);
  }
  HS_RUN(check_polar_edge_history);
  HS_RUN(check_pulled_star_fringe);
  HS_EXPECT_TRUE(
      math::set_display_geometry(0.02f * math::PI_F, 0.98f * math::PI_F));
  HS_RUN(hs_test::FeedbackWhiteBox::test_saturated_offset_holds_infill);
  constexpr float NORTH = 0.2f;
  constexpr float SOUTH = 2.8f;
  HS_EXPECT_TRUE(math::set_display_geometry(NORTH, SOUTH));
  for (const float invalid :
       {-0.01f, std::nextafter(math::PI_F * 0.25f, math::PI_F), SOUTH,
        math::PI_F, std::numeric_limits<float>::quiet_NaN(),
        std::numeric_limits<float>::infinity()}) {
    HS_EXPECT_FALSE(math::set_display_geometry(invalid, SOUTH));
    HS_EXPECT_EQ(math::DISPLAY_NORTH_PHI, NORTH);
    HS_EXPECT_EQ(math::DISPLAY_SOUTH_PHI, SOUTH);
  }
  for (const float invalid :
       {-0.01f, NORTH, std::nextafter(math::PI_F * 0.75f, 0.0f),
        math::PI_F + 0.01f, std::numeric_limits<float>::quiet_NaN(),
        std::numeric_limits<float>::infinity()}) {
    HS_EXPECT_FALSE(math::set_display_geometry(NORTH, invalid));
    HS_EXPECT_EQ(math::DISPLAY_NORTH_PHI, NORTH);
    HS_EXPECT_EQ(math::DISPLAY_SOUTH_PHI, SOUTH);
  }
  return fixture.result();
}

/** @brief Runs the AshCloud camera checks with inset display limits.
 * @return Zero on success, nonzero on failure. */
int run_ashcloud_camera() {
  hs_test::ModuleFixture fixture("AshCloud runtime camera");
  HS_EXPECT_TRUE(
      math::set_display_geometry(.02f * math::PI_F, .98f * math::PI_F));
  math::init_geometry_luts<288, 144>();
  HS_RUN(hs_test::composed_effect_tests::
             test_ash_cloud_shared_column_qualification);
  HS_RUN(hs_test::composed_effect_tests::test_ash_cloud_shared_color_identity);
  HS_RUN(
      hs_test::composed_effect_tests::test_ash_cloud_shared_column_fallbacks);
  return fixture.result();
}
} // namespace

/** @brief Runs the selected display test module.
 * @param argc Argument count including the executable.
 * @param argv Executable and module name.
 * @return Zero on success, one on test failure or two on invalid usage. */
int main(int argc, char **argv) {
  const std::string_view module = argc == 2 ? argv[1] : "";
  if (module == "runtime_display_geometry")
    return run_runtime_display_geometry() ? 1 : 0;
  if (module == "ashcloud_camera")
    return run_ashcloud_camera() ? 1 : 0;
  std::fprintf(stderr, "usage: runtime_display_geometry_check "
                       "runtime_display_geometry|ashcloud_camera\n");
  return 2;
}
