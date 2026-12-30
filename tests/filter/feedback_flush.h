/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Feedback flush test cases and fixtures. */

#include "tests/filter/context.h"
#include "tests/filter/feedback_white_box.h"

#include <functional>

namespace hs_test::filter_tests {

// ============================================================================
// Feedback rendering and spherical-field interpolation
// ============================================================================

/** @brief Owns one feedback style and its pipeline.
 * @tparam W,H Canvas dimensions. */
template <int W, int H> struct FeedbackFixture {
  ::Feedback::Style style; ///< Filter configuration.
  Pipeline<W, H, Filter::Pixel::Feedback<W, H>> pipeline; ///< Borrows style.

  /** @param configured Style to copy into the fixture. */
  explicit FeedbackFixture(const ::Feedback::Style &configured)
      : style(configured), pipeline(Filter::Pixel::Feedback<W, H>(style)) {}
  FeedbackFixture(const FeedbackFixture &) = delete;
  FeedbackFixture &operator=(const FeedbackFixture &) = delete;
};

/** @brief Creates unity-fade feedback with optional style edits.
 * @tparam W,H Canvas dimensions.
 * @tparam Overrides Style editor type.
 * @param overrides Callable applied to the initial style.
 * @return Fixture owning the edited style. */
template <int W, int H, typename Overrides = std::identity>
FeedbackFixture<W, H> feedback_fixture(Overrides overrides = {}) {
  auto style = unity_feedback_style();
  (void)overrides(style);
  return FeedbackFixture<W, H>(style);
}

/** @brief Flushes one feedback frame and advances its display buffer.
 * @param fx Effect owning the display buffers.
 * @param pipe Feedback pipeline. */
inline void flush_once(hs_test::StubEffect &fx, auto &pipe) {
  {
    Canvas canvas(fx);
    (void)pipe.begin_frame(canvas, 1.0f);
  }
  fx.advance_display();
}

/** @brief Seeds and publishes a red intensity ramp across canvas rows.
 * @tparam W,H Canvas dimensions.
 * @param fx Effect owning the display buffers.
 * @param scale Red channel codes per row. */
template <int W, int H>
inline void seed_row_ramp(hs_test::StubEffect &fx, float scale) {
  {
    Canvas canvas(fx);
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x)
        canvas(x, y) = Pixel(static_cast<uint16_t>(y * scale), 0, 0);
  }
  fx.advance_display();
}

/** @brief Flat feedback clears stale pixels before skipping or blending. */
inline void test_feedback_replacing_canvas_clears_stale_pixels() {
  constexpr int W = 32, H = 16;
  const ScopedTemporalSampling sampling(false);
  using Terminal = Filter::Pixel::Feedback<W, H>;
  StubEffect fx(W, H, pipeline_config<Pipeline<W, H, Terminal>>());
  auto fixture = feedback_fixture<W, H>();
  const Pixel red(40000, 0, 0);
  publish_solid(fx, red);
  publish_solid(fx, Pixel(0, 0, 0));
  flush_once(fx, fixture.pipeline);
  HS_EXPECT_EQ(count_lit_canvas(fx), size_t{0});

  publish_solid(fx, red);
  publish_solid(fx, Pixel(0, 40000, 0));
  {
    Canvas canvas(fx);
    HS_EXPECT_TRUE(canvas.keeps_stale_pixels());
    HS_EXPECT_EQ(canvas(0, 0).r, red.r);
    (void)fixture.pipeline.begin_frame(canvas, 0.5f);
  }
  fx.advance_display();
  for (int y = 0; y < H; ++y)
    for (int x = 0; x < W; ++x) {
      const Pixel pixel = fx.get_pixel(x, y);
      HS_EXPECT_EQ(pixel.r, 0);
      HS_EXPECT_NEAR(pixel.g, 20000, 1);
    }
}

/**
 * @brief Verifies the Pixel::Feedback::flush warp-field path.
 * @details A Smoke style with no bound NoiseParams makes noise_warp an identity
 *          map, so the flush blends the previous frame back at the same location,
 *          faded by style.fade — deterministic.
 */
inline void test_feedback_flush_blends_prev_frame() {
  constexpr int W = 32, H = 16; // both divisible by Smoke's downsample (4)
  hs_test::StubEffect fx(W, H);
  ::Feedback::Style style = ::Feedback::Style::Smoke(); // noise stays nullptr
  Pipeline<W, H, Filter::Pixel::Feedback<W, H>> pipe{
      Filter::Pixel::Feedback<W, H>(style)};

  // Frame 1: a bright horizontal band becomes the "previous" frame.
  {
    Canvas c(fx);
    for (int y = 6; y <= 9; ++y)
      for (int x = 0; x < W; ++x)
        c(x, y) = Pixel(40000, 40000, 40000);
  }
  fx.advance_display();

  // Frame 2: empty buffer; flush warps+blends the prev band into it.
  flush_once(fx, pipe);

  const Pixel &band = fx.get_pixel(W / 2, 8);
  HS_EXPECT_FALSE(is_black(band));
  HS_EXPECT_NEAR(band.r, 40000.0f * style.fade, 400);
  HS_EXPECT_TRUE(is_black(fx.get_pixel(W / 2, 0)));

  // Disabled feedback short-circuits flush: a fresh frame stays black.
  pipe.get<Filter::Pixel::Feedback<W, H>>().set_enabled(false);
  flush_once(fx, pipe);
  HS_EXPECT_TRUE(is_black(fx.get_pixel(W / 2, 8)));
}

/**
 * @brief Asserts an aliased pole row carries one physical sample's color.
 * @param fx Effect holding the composited frame.
 * @param w Canvas width.
 * @param y Pole row index.
 * @param pole Color seeded into the pole row before the flush.
 * @details Exact equality requires unity fade and no hue rotation.
 */
inline void expect_pole_row_collapsed(hs_test::StubEffect &fx, int w, int y,
                                      const Pixel &pole) {
  for (int x = 0; x < w; ++x) {
    const Pixel px = fx.get_pixel(x, y);
    HS_EXPECT_EQ(px.r, pole.r);
    HS_EXPECT_EQ(px.g, pole.g);
    HS_EXPECT_EQ(px.b, pole.b);
  }
}

/** @brief Checks a pole row retains a lone sample and leaves its neighbor dark.
 * @param south Whether to probe the south pole. */
inline void check_feedback_pole_sample(bool south) {
  constexpr int W = 32, H = 16;
  const int row = south ? H - 1 : 0;
  constexpr Pixel POLE(12000, 30000, 50000);
  hs_test::StubEffect fx(W, H);
  auto [style, pipe] = feedback_fixture<W, H>();
  {
    Canvas canvas(fx);
    canvas(W / 3, row) = POLE;
  }
  fx.advance_display();
  flush_once(fx, pipe);
  expect_pole_row_collapsed(fx, W, row, POLE);
  for (int x = 0; x < W; ++x)
    HS_EXPECT_TRUE(is_black(fx.get_pixel(x, row == 0 ? 1 : H - 2)));
}

/** @brief Verifies the aliased north pole retains a lone physical sample. */
inline void test_feedback_north_pole_uses_single_physical_sample() {
  check_feedback_pole_sample(false);
}

/** @brief Verifies the aliased south pole retains a lone physical sample. */
inline void test_feedback_south_pole_uses_single_physical_sample() {
  check_feedback_pole_sample(true);
}

/**
 * @brief Verifies one-frame polar reconstruction suppresses longitude
 * aliasing.
 * @details Rows 1 and H-2 sit in the dense infill bands and reconstruct at
 *          their spherical footprint; rows 4 and H-5 lie under the half-
 *          resolution latitude outside that band, where each column pair
 *          composites as its box average, so the stripe flattens to its mean
 *          there too; rows 8 and H-9 have a one-pixel footprint and pass the
 *          stripe through.
 */
inline void test_feedback_polar_rows_use_spherical_footprint() {
  constexpr int W = 64, H = 34;
  const ScopedTemporalSampling one_frame(false);
  hs_test::StubEffect fx(W, H);

  auto [style, pipe] = feedback_fixture<W, H>(
      [&](::Feedback::Style &style) { style.pole_half_res = 1.0f; });

  {
    Canvas c(fx);
    for (int x = 0; x < W; ++x) {
      const Pixel stripe((x & 1) ? 60000 : 0, 0, 0);
      c(x, 1) = stripe;
      c(x, 4) = stripe;
      c(x, 8) = stripe;
      c(x, H - 2) = stripe;
      c(x, H - 5) = stripe;
      c(x, H - 9) = stripe;
    }
  }
  fx.advance_display();
  flush_once(fx, pipe);

  auto expect_reconstructed = [&](int y) {
    uint16_t polar_min = 65535;
    uint16_t polar_max = 0;
    for (int x = 0; x < W; ++x) {
      const uint16_t value = fx.get_pixel(x, y).r;
      polar_min = std::min(polar_min, value);
      polar_max = std::max(polar_max, value);
    }
    HS_EXPECT_GT(polar_min, 25000);
    HS_EXPECT_LT(polar_max, 35000);
  };
  auto expect_stripe = [&](int y) {
    for (int x = 0; x < W; ++x) {
      if (x & 1)
        HS_EXPECT_GT(fx.get_pixel(x, y).r, 58000);
      else
        HS_EXPECT_LT(fx.get_pixel(x, y).r, 2000);
    }
  };

  expect_reconstructed(1);
  expect_reconstructed(4);
  expect_stripe(8);
  expect_reconstructed(H - 2);
  expect_reconstructed(H - 5);
  expect_stripe(H - 9);

  // A zero pole_half_res composites every column, so row 4 keeps the stripe.
  style.pole_half_res = 0.0f;
  {
    Canvas c(fx);
    for (int x = 0; x < W; ++x)
      c(x, 4) = Pixel((x & 1) ? 60000 : 0, 0, 0);
  }
  fx.advance_display();
  flush_once(fx, pipe);
  expect_stripe(4);
}

/**
 * @brief Verifies column-time infill rows reconstruct within each arm.
 * @details Arm A holds a column stripe and arm B a constant: arm B keeps its
 *          value up to both cuts, and arm A's columns a footprint inside its
 *          arm flatten to the stripe mean.
 */
inline void test_feedback_infill_rows_filter_within_arms() {
  constexpr int W = 64, H = 34, HALF = W / 2;
  const ScopedTemporalSampling column_time(true);
  hs_test::StubEffect fx(W, H);

  auto [style, pipe] = feedback_fixture<W, H>();

  constexpr int ROWS[] = {1, H - 2};
  {
    Canvas c(fx);
    for (int y : ROWS)
      for (int x = 0; x < W; ++x)
        c(x, y) = Pixel(x >= HALF ? 60000 : ((x & 1) ? 60000 : 0), 0, 0);
  }
  fx.advance_display();
  flush_once(fx, pipe);

  const hs::SphericalFieldLayout<W, H> layout(
      style.downsample, style.downsample, style.downsample,
      W / style.downsample);
  for (int y : ROWS) {
    const int radius = layout.longitude_filter_width(y) / 2;
    HS_EXPECT_GT(radius, 1);
    for (int x = HALF; x < W; ++x)
      HS_EXPECT_GT(fx.get_pixel(x, y).r, 59000);
    for (int x = radius; x < HALF - radius; ++x) {
      HS_EXPECT_GT(fx.get_pixel(x, y).r, 25000);
      HS_EXPECT_LT(fx.get_pixel(x, y).r, 35000);
    }
  }
}

/**
 * @brief Verifies column-time half-resolution rows interpolate across the
 *        arm cuts from the time-adjacent pairs.
 * @details A static longitude sine under an identity warp passes through at
 *          every column, the columns beside the cuts included.
 */
inline void test_feedback_half_res_rows_interpolate_across_cuts() {
  constexpr int W = 64, H = 34;
  const ScopedTemporalSampling column_time(true);
  hs_test::StubEffect fx(W, H);

  auto [style, pipe] = feedback_fixture<W, H>(
      [&](::Feedback::Style &style) { style.pole_half_res = 1.0f; });

  constexpr int ROWS[] = {4, H - 5};
  auto field = [](int x) {
    return 30000.0f + 20000.0f * std::sin(2.0f * math::PI_F * x / W);
  };
  for (int frame = 0; frame < 2; ++frame) {
    {
      Canvas c(fx);
      for (int y : ROWS)
        for (int x = 0; x < W; ++x)
          c(x, y) = Pixel(static_cast<uint16_t>(field(x)), 0, 0);
    }
    fx.advance_display();
  }
  flush_once(fx, pipe);

  for (int y : ROWS)
    for (int x = 0; x < W; ++x)
      HS_EXPECT_NEAR(fx.get_pixel(x, y).r, field(x), 200.0f);
}

/**
 * @brief Verifies flush() honors the segment clip.
 * @details The prev frame is bright at every row but the clip restricts
 *          rendering to a sub-band; rows outside the margin-expanded render band
 *          must stay untouched.
 */
inline void test_feedback_flush_respects_clip() {
  constexpr int W = 32, H = 16; // both divisible by Smoke's downsample (4)
  hs_test::StubEffect fx(W, H);
  ::Feedback::Style style = ::Feedback::Style::Smoke(); // identity warp
  Pipeline<W, H, Filter::Pixel::Feedback<W, H>> pipe{
      Filter::Pixel::Feedback<W, H>(style)};

  publish_solid(fx, Pixel(40000, 40000, 40000));

  // Restrict this board to the y-band [8,12). With the default margin of 1 the
  // render band is [7,13); rows outside it must not be written.
  fx.set_clip(8, 12, 0, W);

  // Frame 2: empty buffer; clipped flush warps+blends only within the band.
  flush_once(fx, pipe);

  // Inside the band: carried over and faded.
  HS_EXPECT_FALSE(is_black(fx.get_pixel(W / 2, 9)));
  HS_EXPECT_FALSE(is_black(fx.get_pixel(W / 2, 7)));
  HS_EXPECT_FALSE(is_black(fx.get_pixel(W / 2, 12)));
  HS_EXPECT_TRUE(is_black(fx.get_pixel(W / 2, 6)));
  HS_EXPECT_TRUE(is_black(fx.get_pixel(W / 2, 13)));
  // Outside the render band: untouched despite the prev frame being lit there.
  HS_EXPECT_TRUE(is_black(fx.get_pixel(W / 2, 0)));
  HS_EXPECT_TRUE(is_black(fx.get_pixel(W / 2, 5)));
  HS_EXPECT_TRUE(is_black(fx.get_pixel(W / 2, 15)));
}

/**
 * @brief Verifies the Pixel::Feedback::flush warp path under a NON-identity warp,
 *        end to end through the coarse-grid + bilinear-upsample pipeline.
 * @details melt_warp slerps every sample direction toward the north pole,
 *          independent of x. A bright source band at row R must reappear at
 *          the row whose warp samples R (within the coarse-grid bilerp's 1px
 *          shift), and row R must go dark.
 */
inline void test_feedback_flush_melt_warp_displaces_south() {
  constexpr int W = 64, H = 64; // both divisible by the downsample (4)
  hs_test::StubEffect fx(W, H);

  // Zero hue_shift isolates the spatial warp; with noise unbound melt_warp is
  // deterministic. speed=6 gives a multi-pixel southward shift.
  auto [style, pipe] = feedback_fixture<W, H>([&](::Feedback::Style &style) {
    style.space_fn = &::Feedback::melt_warp;
    style.speed = 6.0f;
    style.fade = 0.9f;
  });

  // Frame 1: a full-width bright band (3 rows thick) becomes the "previous" frame.
  constexpr int R = 40; // band center, southern hemisphere
  {
    Canvas c(fx);
    for (int y = R - 1; y <= R + 1; ++y)
      for (int x = 0; x < W; ++x)
        c(x, y) = Pixel(40000, 40000, 40000);
  }
  fx.advance_display();

  // Frame 2: empty buffer; the melt flush warps + blends the band into it.
  flush_once(fx, pipe);

  // Oracle: the output row that samples source row R. by(y) = warped source row
  // for output row y, computed with the production helpers (x-independent, so use
  // column 0). Pick the y whose source row is closest to the band center.
  auto by = [&](int y) {
    const math::Vector v = math::pixel_to_vector<W, H>(0, y);
    return math::phi_to_y<H>(math::Spherical(style.space_fn(v, style)).phi);
  };
  int oracle_y = R;
  float best = static_cast<float>(H);
  for (int y = 0; y < H; ++y) {
    float d = std::abs(by(y) - static_cast<float>(R));
    if (d < best) {
      best = d;
      oracle_y = y;
    }
  }

  // Find the output band by per-row brightness (band is full width, so summing
  // each row is robust to the bilerp's small per-pixel spread).
  auto row_sum = [&](int y) {
    uint64_t s = 0;
    for (int x = 0; x < W; ++x)
      s += fx.get_pixel(x, y).r;
    return s;
  };
  int peak_y = 0;
  uint64_t peak = 0;
  for (int y = 0; y < H; ++y) {
    uint64_t s = row_sum(y);
    if (s > peak) {
      peak = s;
      peak_y = y;
    }
  }

  // The band drifted south to the predicted row (within the coarse bilerp's 1px),
  // strictly past where an identity warp would have left it.
  HS_EXPECT_GT(peak, (uint64_t)0); // the warped band actually rendered
  HS_EXPECT_TRUE(std::abs(peak_y - oracle_y) <= 1);
  HS_EXPECT_GT(oracle_y, R);   // melt drifts south (y increases)
  HS_EXPECT_GT(peak_y, R + 2); // a real, multi-pixel displacement
  // Row R's source row is north of the band, so nothing bright maps back onto it.
  HS_EXPECT_LT(row_sum(R), peak / 4);
}

/** @brief Rotates a cap sample about the Z axis.
 * @param v Sample direction.
 * @param angle Rotation in radians.
 * @return Rotated direction. */
inline math::Vector cap_rotation(const math::Vector &v, float angle) {
  const float c = std::cos(angle);
  const float s = std::sin(angle);
  return math::Vector(c * v.x - s * v.y, s * v.x + c * v.y, v.z);
}

/** @brief Fixed rotation of the north cap.
 * @param v Sample direction.
 * @return Warped direction. */
inline math::Vector north_cap_rotation_warp(const math::Vector &v,
                                            const ::Feedback::Style &) {
  return cap_rotation(v, 0.1f);
}

/// Current cap rotation in radians.
inline float animated_cap_rotation_angle = 0.0f;

/** @brief Rotation by the current cap angle.
 * @param v Sample direction.
 * @return Warped direction. */
inline math::Vector animated_cap_rotation_warp(const math::Vector &v,
                                               const ::Feedback::Style &) {
  return cap_rotation(v, animated_cap_rotation_angle);
}

/** @brief Dense per-pixel projection and periodic box-filter reference.
 * @tparam W Frame width.
 * @tparam H Frame height.
 * @param y Output row.
 * @param downsample Number of dense cap rows at each end, and columns between
 * control samples.
 * @param style Feedback warp parameters.
 * @param interpolate Whether a north-cap row's targets interpolate its control
 * samples' cap-plane offsets instead of evaluating the warp at every column.
 * @return Expected seed_row_ramp() row sampled at each longitude; taps outside
 * the display are black. */
template <int W, int H>
inline std::array<float, W>
expected_feedback_source_row(int y, int downsample,
                             const ::Feedback::Style &style,
                             bool interpolate = false) {
  using Geometry = math::DisplayGeometry<H>;
  const float ROW_RADIANS =
      (Geometry::SOUTH_PHI - Geometry::NORTH_PHI) / (H - 1);
  const auto sampled_ramp = [](float row) {
    constexpr float LAST = H - 1;
    return row <= LAST ? std::max(row, 0.0f)
                       : std::max(LAST * (LAST + 1.0f - row), 0.0f);
  };
  const auto cap_point = [](const math::Vector &v) {
    const float horizontal = std::hypot(v.x, v.z);
    const float scale =
        horizontal > 0.0f ? std::atan2(horizontal, v.y) / horizontal : 0.0f;
    return std::array{v.x * scale, v.z * scale};
  };
  const auto target_angle = [&](int x) {
    const math::Vector v = math::pixel_to_vector<W, H>(x, y);
    if (!interpolate)
      return std::acos(std::clamp(style.space_fn(v, style).y, -1.0f, 1.0f));
    auto target = cap_point(v);
    const float mix = static_cast<float>(x % downsample) / downsample;
    for (int edge : {0, 1}) {
      const int control = (x / downsample + edge) * downsample % W;
      const math::Vector from = math::pixel_to_vector<W, H>(control, y);
      const auto a = cap_point(from),
                 b = cap_point(style.space_fn(from, style));
      for (int k : {0, 1})
        target[k] += (edge ? mix : 1.0f - mix) * (b[k] - a[k]);
    }
    return std::hypot(target[0], target[1]);
  };
  std::array<float, W> source{};
  std::array<float, W> reconstructed{};
  for (int x = 0; x < W; ++x) {
    source[x] =
        sampled_ramp((target_angle(x) - Geometry::NORTH_PHI) / ROW_RADIANS);
  }
  const bool north_infill =
      y < downsample && (!Geometry::HAS_NORTH_POLE || y > 0);
  const bool south_infill =
      y >= H - downsample && (!Geometry::HAS_SOUTH_POLE || y < H - 1);
  if (!north_infill && !south_infill)
    return source;
  const float SINE = std::sin(Geometry::NORTH_PHI + y * ROW_RADIANS);
  int width = W;
  if (SINE > 1.0f / W) {
    const int ODD_WIDTH =
        2 * (static_cast<int>(std::ceil(1.0f / SINE)) / 2) + 1;
    if (ODD_WIDTH < W - 1)
      width = ODD_WIDTH;
  }
  for (int x = 0; x < W; ++x) {
    double sum = 0.0;
    for (int tap = 0; tap < width; ++tap) {
      const int source_x = (x + tap - width / 2 + W) % W;
      sum += source[source_x];
    }
    reconstructed[x] = static_cast<float>(sum / width);
  }
  return reconstructed;
}

/**
 * @brief Verifies north-cap rows use warp values evaluated at their latitude.
 * @details Compares the one-frame warp; column time is off.
 */
inline void test_feedback_north_cap_uses_exact_control_rows() {
  constexpr int W = 64, H = 64;
  const ScopedTemporalSampling one_frame(false);
  constexpr int DOWNSAMPLE = 4;
  constexpr float ROW_SCALE = 1000.0f;
  hs_test::StubEffect fx(W, H);

  auto [style, pipe] = feedback_fixture<W, H>([&](::Feedback::Style &style) {
    style.space_fn = &north_cap_rotation_warp;
    style.downsample = DOWNSAMPLE;
  });

  seed_row_ramp<W, H>(fx, ROW_SCALE);

  flush_once(fx, pipe);

  float first_offset = 0.0f;
  bool offsets_vary = false;
  for (int y = 1; y < DOWNSAMPLE; ++y) {
    const auto expected =
        expected_feedback_source_row<W, H>(y, DOWNSAMPLE, style);
    for (int x = 0; x < W; x += DOWNSAMPLE)
      HS_EXPECT_NEAR(fx.get_pixel(x, y).r / ROW_SCALE, expected[x], 0.02f);
    const float sampled_y = fx.get_pixel(0, y).r / ROW_SCALE;
    const float offset = sampled_y - static_cast<float>(y);
    if (y == 1)
      first_offset = offset;
    else if (std::abs(offset - first_offset) > 1e-3f)
      offsets_vary = true;
  }
  // Each cap row evaluates the warp at its own latitude; a collapse onto one
  // shared control row would give every cap row an identical displacement.
  HS_EXPECT_TRUE(offsets_vary);
}

/**
 * @brief Verifies animated polar controls use the compositor's longitudes.
 * @details Compares the one-frame warp; column time is off.
 */
inline void test_feedback_animated_cap_controls_match_compositor_lattice() {
  constexpr int W = 64, H = 34;
  const ScopedTemporalSampling one_frame(false);
  constexpr int DOWNSAMPLE = 4;
  constexpr float ROW_SCALE = 1000.0f;
  hs_test::StubEffect fx(W, H);

  auto [style, pipe] = feedback_fixture<W, H>([&](::Feedback::Style &style) {
    style.space_fn = &animated_cap_rotation_warp;
    style.downsample = DOWNSAMPLE;
  });

  for (float angle : {0.15f, 0.35f, -0.25f}) {
    animated_cap_rotation_angle = angle;
    seed_row_ramp<W, H>(fx, ROW_SCALE);

    flush_once(fx, pipe);

    for (int y = 1; y < DOWNSAMPLE; ++y) {
      const auto expected =
          expected_feedback_source_row<W, H>(y, DOWNSAMPLE, style);
      for (int x = 0; x < W; x += DOWNSAMPLE) {
        const float sampled_y = fx.get_pixel(x, y).r / ROW_SCALE;
        HS_EXPECT_NEAR(sampled_y, expected[x], 0.02f);
      }
    }
  }
}

/**
 * @brief Verifies projected pole displacement retains its longitude branch.
 */
inline void test_feedback_poles_resolve_one_source_longitude() {
  constexpr int W = 64, H = 64;
  hs_test::StubEffect fx(W, H);
  auto [style, pipe] = feedback_fixture<W, H>([&](::Feedback::Style &style) {
    style.space_fn = &north_cap_rotation_warp;
  });

  {
    Canvas c(fx);
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x)
        c(x, y) = Pixel(static_cast<uint16_t>(x * 900 + 1000), 0, 0);
  }
  fx.advance_display();
  flush_once(fx, pipe);

  for (int y : {0, H - 1}) {
    const uint16_t expected = fx.get_pixel(0, y).r;
    HS_EXPECT_NEAR(expected, y == 0 ? 32 * 900 + 1000 : 1000, 300.0f);
    for (int x = 4; x < W; x += 4)
      HS_EXPECT_NEAR(fx.get_pixel(x, y).r, expected, 2.0f);
  }
}

/** @brief An axial warp reads the opposite pole's color. */
inline void test_feedback_antipodal_poles() {
  constexpr int W = 64, H = 64;
  const ScopedTemporalSampling one_frame(false);
  hs_test::StubEffect fx(W, H);
  auto [style, pipe] = feedback_fixture<W, H>([](::Feedback::Style &style) {
    style.space_fn = [](const math::Vector &v, const ::Feedback::Style &) {
      return math::Vector(0.0f, v.y > 0.0f ? -1.0f : 1.0f, 0.0f);
    };
  });
  seed_row_ramp<W, H>(fx, 1000.0f);
  flush_once(fx, pipe);
  HS_EXPECT_NEAR(fx.get_pixel(0, 0).r, 63000.0f, 100.0f);
  HS_EXPECT_NEAR(fx.get_pixel(0, H - 1).r, 0.0f, 100.0f);
}

/** @brief Longitude-dependent shift in both angles.
 * @param v Sample direction.
 * @return Warped direction. */
inline math::Vector midpoint_test_warp(const math::Vector &v,
                                       const ::Feedback::Style &) {
  const math::Spherical s(v);
  return math::Vector(math::Spherical(s.theta + 0.1f * sinf(s.theta),
                                      s.phi + 0.02f * sinf(s.theta)));
}

/** @brief
 * Half-resolution feedback samples warp at the paired-column midpoint.
 */
inline void test_feedback_half_res_warp_uses_pair_midpoint() {
  constexpr int W = 64, H = 34;
  std::array<Pixel, W> full{};
  for (bool half_res : {false, true}) {
    hs_test::StubEffect fx(W, H);
    auto [style, pipe] = feedback_fixture<W, H>([&](::Feedback::Style &style) {
      style.space_fn = &midpoint_test_warp;
      style.pole_half_res = half_res ? 2.0f : 0.0f;
    });
    {
      Canvas c(fx);
      for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x)
          c(x, y) = Pixel(static_cast<uint16_t>(x * 900),
                          static_cast<uint16_t>(y * 1500), 0);
    }
    fx.advance_display();
    flush_once(fx, pipe);
    if (!half_res) {
      for (int x = 0; x < W; ++x)
        full[x] = fx.get_pixel(x, 8);
    } else {
      auto midpoint = [&](int x, auto channel) {
        return (full[x].*channel + full[x + 1].*channel) * 0.5f;
      };
      for (int x = 8; x < 24; x += 2) {
        for (auto channel : {&Pixel::r, &Pixel::g}) {
          const float own = midpoint(x, channel);
          const float left = midpoint(x - 2, channel);
          const float right = midpoint(x + 2, channel);
          HS_EXPECT_NEAR(fx.get_pixel(x, 8).*channel,
                         0.75f * own + 0.25f * left, 4.0f);
          HS_EXPECT_NEAR(fx.get_pixel(x + 1, 8).*channel,
                         0.75f * own + 0.25f * right, 4.0f);
        }
      }
    }
  }
}

/** @brief Oscillating shift along a meridian.
 * @param v Sample direction.
 * @return Warped direction. */
inline math::Vector metric_row_test_warp(const math::Vector &v,
                                         const ::Feedback::Style &) {
  const math::Spherical s(v);
  const float delta = 0.08f * std::sin(s.phi) * std::sin(18.0f * s.phi);
  return math::Vector(math::Spherical(s.theta, s.phi + delta));
}

/**
 * @brief Verifies the feedback row lattice follows its spherical metric.
 */
inline void test_feedback_spherical_ring_control_rows() {
  constexpr int W = 64, H = 64;
  constexpr int DOWNSAMPLE = 4;
  constexpr float ROW_SCALE = 1000.0f;
  hs_test::StubEffect fx(W, H);

  auto [style, pipe] = feedback_fixture<W, H>([&](::Feedback::Style &style) {
    style.space_fn = &metric_row_test_warp;
    style.downsample = DOWNSAMPLE;
    style.pole_half_res = 0.0f;
  });

  seed_row_ramp<W, H>(fx, ROW_SCALE);

  flush_once(fx, pipe);

  constexpr hs::SphericalFieldLayout<W, H> LAYOUT(DOWNSAMPLE, DOWNSAMPLE,
                                                  DOWNSAMPLE, W / DOWNSAMPLE);
  for (int ring_index = 0; ring_index < LAYOUT.ring_count(); ++ring_index) {
    const int y = LAYOUT.ring(ring_index).y;
    const math::Vector warped =
        metric_row_test_warp(math::pixel_to_vector<W, H>(0, y), style);
    const float expected_y = math::phi_to_y<H>(math::Spherical(warped).phi);
    const float sampled_y = fx.get_pixel(0, y).r / ROW_SCALE;
    HS_EXPECT_NEAR(sampled_y, expected_y, 0.02f);
  }
  HS_EXPECT_LE(LAYOUT.sample_count(), (W / DOWNSAMPLE) * LAYOUT.ring_count());
}

/**
 * @brief Verifies equirectangular-offset interpolation on the compact ring field.
 * @details Models bilinear offsets, including polar rows; Feedback uses cap-plane
 * offsets there. The baseline steps sin(phi)-scaled rows without the ring table.
 */
inline void test_spherical_field_layout_angular_error() {
  constexpr int W = 288, H = 144;
  constexpr int DOWNSAMPLE = 4;
  constexpr hs::SphericalFieldLayout<W, H> LAYOUT(DOWNSAMPLE, DOWNSAMPLE,
                                                  DOWNSAMPLE, W / DOWNSAMPLE);
  struct Offset {
    float x;
    float y;
  };
  struct TangentError {
    float east;
    float down;
  };
  // Log map of `measured` at `reference`, resolved on the equirect east/down
  // basis at (x, y): a great-circle error split into its azimuthal and
  // meridional parts.
  auto tangent_error = [](const math::Vector &reference,
                          const math::Vector &measured, int x, int y) {
    const float theta = (2.0f * math::PI_F * x) / W;
    const float phi = math::y_to_phi<H>(y);
    const math::Vector east(-std::sin(theta), 0.0f, std::cos(theta));
    const math::Vector down(std::cos(phi) * std::cos(theta), -std::sin(phi),
                            std::cos(phi) * std::sin(theta));
    const float c = hs::clamp(math::dot(reference, measured), -1.0f, 1.0f);
    const math::Vector u = measured - reference * c;
    const float len_sq = math::dot(u, u);
    if (len_sq < math::EPS_NORMALIZE_SQ)
      return TangentError{0.0f, 0.0f};
    const math::Vector delta =
        u * (math::fast_acos(c) * math::fast_rsqrt(len_sq));
    return TangentError{math::dot(delta, east), math::dot(delta, down)};
  };
  Animation::NoiseParams noise;
  ::Feedback::Style style{};
  style.noise = &noise;
  style.amplitude = 3.99f;
  style.frequency = 0.37036f;
  style.speed = 2.625f;
  style.scale = 50.0f;
  std::vector<Offset> controls(LAYOUT.sample_count());
  std::vector<Offset> expanded(LAYOUT.ring_count() * (W / DOWNSAMPLE));
  hs::SphericalField<Offset, W, H> field(controls.data(), LAYOUT);
  double east_sq = 0.0;
  double down_sq = 0.0;
  double polar_error = 0.0;
  double equator_error = 0.0;
  double metric_polar_error = 0.0;
  double polar_weight = 0.0;
  double equator_weight = 0.0;

  // Shortest pixel offset from (x, y) to the warped position.
  auto exact_offset = [&](const math::Vector &position, float x, float y) {
    const math::Spherical warped(style.space_fn(position, style));
    float dx = warped.theta * W / (2.0f * math::PI_F) - x;
    if (dx > W * 0.5f)
      dx -= W;
    else if (dx < -W * 0.5f)
      dx += W;
    return Offset{dx, math::phi_to_y<H>(warped.phi) - y};
  };
  auto displace = [](int x, int y, const Offset &offset) {
    float source_x = std::fmod(x + offset.x, static_cast<float>(W));
    if (source_x < 0.0f)
      source_x += W;
    return math::pixel_to_vector<W, H>(source_x, y + offset.y);
  };

  for (int frame = 0; frame < 8; ++frame) {
    noise.time = 7.0f + frame * 3.25f;
    style.sync_noise();
    field.populate(0, LAYOUT.ring_count() - 1,
                   [&](const math::Vector &position, const auto &point) {
                     return exact_offset(position, point.x, point.y);
                   });

    auto circular_lerp = [](const Offset &a, Offset b, float t) {
      if (b.x - a.x > W * 0.5f)
        b.x -= W;
      else if (b.x - a.x < -W * 0.5f)
        b.x += W;
      return Offset{hs::lerp(a.x, b.x, t), hs::lerp(a.y, b.y, t)};
    };
    for (int ring_index = 0; ring_index < LAYOUT.ring_count(); ++ring_index) {
      const auto ring = LAYOUT.ring(ring_index);
      for (int x = 0; x < W; x += DOWNSAMPLE) {
        const auto longitude = LAYOUT.longitude_bounded(ring, x);
        expanded[ring_index * (W / DOWNSAMPLE) + x / DOWNSAMPLE] =
            circular_lerp(controls[longitude.left], controls[longitude.right],
                          longitude.mix);
      }
    }

    auto approximate = [&](int x, int y) {
      const auto latitude = LAYOUT.row(y);
      const int lower_ring = LAYOUT.ring_index_at_or_before(y);
      const int upper_ring = LAYOUT.ring_index_at_or_after(y);
      const int coarse_x = x / DOWNSAMPLE;
      const int next_x = coarse_x + 1 < W / DOWNSAMPLE ? coarse_x + 1 : 0;
      const float fx = static_cast<float>(x % DOWNSAMPLE) / DOWNSAMPLE;
      const int row0 = lower_ring * (W / DOWNSAMPLE);
      const int row1 = upper_ring * (W / DOWNSAMPLE);
      const Offset lower =
          circular_lerp(expanded[row0 + coarse_x], expanded[row0 + next_x], fx);
      const Offset upper =
          circular_lerp(expanded[row1 + coarse_x], expanded[row1 + next_x], fx);
      return displace(x, y, circular_lerp(lower, upper, latitude.mix));
    };

    auto pixel_offset = [&](int x, int y) {
      return exact_offset(math::pixel_to_vector<W, H>(x, y), x, y);
    };
    auto metric_approximate = [&](int x, int y) {
      int y0 = 0;
      int y1 = 0;
      while (y1 < y) {
        y0 = y1;
        int step = static_cast<int>(
            DOWNSAMPLE * std::sin(math::y_to_phi<H>(y1)) + 0.5f);
        step = hs::clamp(step, 1, DOWNSAMPLE);
        y1 = std::min(y1 + step, H - 1);
      }
      const int x0 = (x / DOWNSAMPLE) * DOWNSAMPLE;
      const int x1 = (x0 + DOWNSAMPLE) % W;
      const float fx = static_cast<float>(x - x0) / DOWNSAMPLE;
      const float fy = y1 == y0 ? 0.0f : static_cast<float>(y - y0) / (y1 - y0);
      const Offset lower =
          circular_lerp(pixel_offset(x0, y0), pixel_offset(x1, y0), fx);
      const Offset upper =
          circular_lerp(pixel_offset(x0, y1), pixel_offset(x1, y1), fx);
      return displace(x, y, circular_lerp(lower, upper, fy));
    };

    for (int y = 5; y < 88; y += 2)
      for (int x = 3; x < W; x += 8) {
        const math::Vector source = math::pixel_to_vector<W, H>(x, y);
        const math::Vector exact = style.space_fn(source, style);
        const math::Vector got = approximate(x, y);
        const TangentError error = tangent_error(exact, got, x, y);
        const double area_weight = std::sin(math::y_to_phi<H>(y));
        east_sq += area_weight * error.east * error.east;
        down_sq += area_weight * error.down * error.down;
        const float angular_error = math::angle_between(exact, got);
        if (y < 32) {
          polar_error += area_weight * angular_error;
          metric_polar_error +=
              area_weight *
              math::angle_between(exact, metric_approximate(x, y));
          polar_weight += area_weight;
        } else if (y >= 56) {
          equator_error += area_weight * angular_error;
          equator_weight += area_weight;
        }
      }
  }

  const double direction_ratio = east_sq / down_sq;
  polar_error /= polar_weight;
  equator_error /= equator_weight;
  metric_polar_error /= polar_weight;
  HS_EXPECT_GT(direction_ratio, 0.7);
  HS_EXPECT_LT(direction_ratio, 1.3);
  HS_EXPECT_LT(polar_error, equator_error * 1.35);
  HS_EXPECT_LT(equator_error, polar_error * 1.35);
  HS_EXPECT_LT(polar_error, metric_polar_error * 1.42);
}

/** @brief Displaces longitude alone, alternating a near-half-turn against a
 * small opposing step so adjacent controls straddle the seam correction.
 * @param v Sample direction.
 * @return Shifted direction at the original latitude. */
inline math::Vector opposed_seam_warp(const math::Vector &v,
                                      const ::Feedback::Style &) {
  const math::Spherical s(v);
  const int band =
      static_cast<int>(std::floor(s.theta * (256.0f / (2.0f * math::PI_F))));
  const float shift = (band & 1) ? (0.999f * math::PI_F) : (-0.1f * math::PI_F);
  return math::Vector(math::Spherical(s.theta + shift, s.phi));
}

/**
 * @brief Verifies a longitude-only warp samples its own latitude row.
 * @details Seam correction can push the column outside the [-W, 2W) domain
 * of `sample_bilinear_prev` and into a neighbouring framebuffer row.
 */
inline void test_feedback_seam_warp_keeps_its_latitude_row() {
  constexpr int W = 288, H = 32;
  const ScopedTemporalSampling one_frame(false);
  constexpr int DOWNSAMPLE = 4;
  constexpr float ROW_SCALE = 1000.0f;
  hs_test::StubEffect fx(W, H);

  auto [style, pipe] = feedback_fixture<W, H>([&](::Feedback::Style &style) {
    style.space_fn = &opposed_seam_warp;
    style.downsample = DOWNSAMPLE;
  });

  seed_row_ramp<W, H>(fx, ROW_SCALE);

  fx.set_margin(0);
  fx.set_clip(0, H, 0, W);
  flush_once(fx, pipe);

  // Polar rows interpolate cap-plane offsets rather than column offsets, and
  // this warp's alternating half-turns put their targets across the pole.
  for (int y = 1; y < H - 1; ++y) {
    if (hs::SphericalFieldLayout<W, H>::latitude_sine(y) <
        Filter::Pixel::Feedback<W, H>::POLAR_TARGET_SINE)
      continue;
    for (int x = 0; x < W; ++x) {
      const float sampled_row = fx.get_pixel(x, y).r / ROW_SCALE;
      HS_EXPECT_NEAR(sampled_row, static_cast<float>(y), 0.25f);
    }
  }
}

/**
 * @brief Verifies cached top-band clips share fully populated cap controls.
 * @details Compares the one-frame warp; column time is off.
 */
inline void test_feedback_cached_north_cap_clips_share_control_rows() {
  constexpr int W = 64, H = 64;
  const ScopedTemporalSampling one_frame(false);
  constexpr int DOWNSAMPLE = 4;
  constexpr float ROW_SCALE = 1000.0f;
  hs_test::StubEffect fx(W, H);
  Animation::NoiseParams noise;
  ScratchScope persistent_scope(persistent_arena);

  auto [style, pipe] = feedback_fixture<W, H>([&](::Feedback::Style &style) {
    style.space_fn = &::Feedback::noise_warp;
    style.noise = &noise;
    style.amplitude = 10.0f;
    style.frequency = 0.2f;
    style.speed = 0.0f;
    style.scale = 8.0f;
    style.downsample = DOWNSAMPLE;
    style.sync_noise();
  });
  pipe.get<Filter::Pixel::Feedback<W, H>>().init_storage(persistent_arena);
  auto expect_rows = [&](int begin, int end) {
    for (int y = begin; y < end; ++y) {
      const auto expected =
          expected_feedback_source_row<W, H>(y, DOWNSAMPLE, style, true);
      for (int x = 0; x < W; ++x)
        HS_EXPECT_NEAR(fx.get_pixel(x, y).r / ROW_SCALE, expected[x], 0.03f);
    }
  };

  fx.set_margin(0);
  seed_row_ramp<W, H>(fx, ROW_SCALE);
  fx.set_clip(0, 2, 0, W);
  flush_once(fx, pipe);
  expect_rows(0, 2);

  seed_row_ramp<W, H>(fx, ROW_SCALE);
  fx.set_clip(2, 4, 0, W);
  flush_once(fx, pipe);
  expect_rows(2, 4);
}

/**
 * @brief Verifies the polar rows land every pixel on its warp target.
 * @details Encodes each pixel's own direction into the previous frame, flushes
 * once through the identity colour path, and decodes where each output pixel
 * sampled from. A strong static twist near the poles moves targets far in
 * longitude between lattice rings. The cap-plane reconstruction must stay
 * within a fraction of the row pitch. Targets past a missing pole row read
 * black. Column time is off.
 */
inline void test_feedback_polar_rows_hit_their_targets() {
  constexpr int W = 288, H = 144;
  const ScopedTemporalSampling one_frame(false);
  hs_test::StubEffect fx(W, H);
  ScratchScope persistent_scope(persistent_arena);
  Animation::NoiseParams noise;
  noise.set_seed(12345);
  ::Feedback::Style style = ::Feedback::Style::LooseWormhole();
  style.noise = &noise;
  style.sync_noise();
  style.hue_shift = 0.0f;
  style.fade = 1.0f;
  style.pole_half_res = 0.0f;
  Pipeline<W, H, Filter::Pixel::Feedback<W, H>> pipe{
      Filter::Pixel::Feedback<W, H>(style)};
  pipe.get<Filter::Pixel::Feedback<W, H>>().init_storage(persistent_arena);

  auto encode = [](float c) {
    return static_cast<uint16_t>((c + 1.0f) * 0.5f * 65535.0f + 0.5f);
  };
  auto decode = [](uint16_t c) { return c / 65535.0f * 2.0f - 1.0f; };
  {
    Canvas c(fx);
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x) {
        const math::Vector v = math::pixel_to_vector<W, H>(x, y);
        c(x, y) = Pixel(encode(v.x), encode(v.y), encode(v.z));
      }
  }
  fx.advance_display();
  flush_once(fx, pipe);

  using Geometry = math::DisplayGeometry<H>;
  constexpr float TOLERANCE = 0.5f * math::PI_F / 180.0f;
  constexpr float TOLERANCE_ROWS = TOLERANCE * Geometry::ROWS_PER_RADIAN;
  float worst = 0.0f;
  int compared = 0;
  int outside = 0;
  for (int y = 1; y < H - 1; ++y) {
    if (hs::SphericalFieldLayout<W, H>::latitude_sine(y) >=
        Filter::Pixel::Feedback<W, H>::POLAR_TARGET_SINE)
      continue;
    for (int x = 0; x < W; ++x) {
      const Pixel p = fx.get_pixel(x, y);
      const math::Vector want =
          style.space_fn(math::pixel_to_vector<W, H>(x, y), style).normalized();
      const float row =
          (std::acos(hs::clamp(want.y, -1.0f, 1.0f)) - Geometry::NORTH_PHI) *
          Geometry::ROWS_PER_RADIAN;
      const float overshoot =
          std::max(Geometry::HAS_NORTH_POLE ? -1.0f * H : -row,
                   Geometry::HAS_SOUTH_POLE ? -1.0f * H : row - (H - 1));
      if (overshoot > 1.0f + TOLERANCE_ROWS) {
        ++outside;
        HS_EXPECT_TRUE(is_black(p));
      }
      // Within the tolerance of the edge a sample may blend with black.
      if (overshoot > -TOLERANCE_ROWS)
        continue;
      ++compared;
      const math::Vector got =
          math::Vector(decode(p.r), decode(p.g), decode(p.b)).normalized();
      worst = std::max(worst,
                       std::acos(hs::clamp(math::dot(got, want), -1.0f, 1.0f)));
    }
  }
  std::printf("  polar rows: compared=%d outside=%d worst=%.4f rad\n", compared,
              outside, worst);
  HS_EXPECT_GT(compared, 0);
  HS_EXPECT_EQ(outside > 0,
               !Geometry::HAS_NORTH_POLE || !Geometry::HAS_SOUTH_POLE);
  HS_EXPECT_LT(worst, TOLERANCE);
}

/** @brief Cached warp reuse matches uncached rendering. */
inline void test_feedback_warp_cache_matches_uncached() {
  constexpr int W = 64, H = 64; // both divisible by the downsample (4)
  constexpr int FRAMES = 8;
  // Frames 2-4 isolate amplitude and seed edits on a populated cache entry.
  constexpr int CLIP_BEGIN[FRAMES] = {20, 20, 24, 24, 24, 20, 36, 24};

  // Only one Effect may be alive at a time (shared static buffers), so the
  // two pipelines run sequentially over recorded frames.
  auto run = [&](bool cached) {
    std::vector<std::vector<Pixel>> frames;
    hs_test::StubEffect fx(W, H);
    ScratchScope persistent_scope(persistent_arena);
    Animation::NoiseParams np;
    ::Feedback::Style s{};
    s.noise = &np;
    s.amplitude = 3.0f;
    s.frequency = 0.3f;
    s.speed = 0.0f;
    s.scale = 5.0f;
    s.fade = 0.9f;

    Pipeline<W, H, Filter::Pixel::Feedback<W, H>> pipe{
        Filter::Pixel::Feedback<W, H>(s)};
    const size_t cache_offset = persistent_arena.get_offset();
    if (cached)
      pipe.template get<Filter::Pixel::Feedback<W, H>>().init_storage(
          persistent_arena);

    {
      Canvas c(fx);
      for (int y = 20; y <= 44; ++y)
        for (int x = 8; x < W; x += 3)
          c(x, y) = Pixel(40000, 20000 + 400 * y, 60000);
    }
    fx.advance_display();

    for (int frame = 0; frame < FRAMES; ++frame) {
      fx.set_margin(0);
      fx.set_clip(CLIP_BEGIN[frame], CLIP_BEGIN[frame] + 8, 0, W);
      if (frame == 3)
        s.amplitude = 4.5f; // key change: repopulate
      if (frame == 4)
        np.set_seed(4242); // seed-only change: repopulate
      if (frame == 5)
        s.speed = 1.0f; // time-varying: miss every frame
      if (frame == 6 && cached) {
        persistent_arena.set_offset(cache_offset);
        pipe.template get<Filter::Pixel::Feedback<W, H>>().init_storage(
            persistent_arena);
      }
      s.sync_noise();

      {
        Canvas c(fx);
        const auto &feedback =
            pipe.template get<Filter::Pixel::Feedback<W, H>>();
        const size_t fills_before = FeedbackWhiteBox::fills(feedback);
        if (cached && frame == 1)
          HS_EXPECT_TRUE(FeedbackWhiteBox::holds(feedback, c));
        (void)pipe.begin_frame(c, 1.0f);
        if (cached && frame <= 1) {
          HS_EXPECT_TRUE(FeedbackWhiteBox::holds(feedback, c));
          HS_EXPECT_EQ(FeedbackWhiteBox::fills(feedback), size_t{1});
          if (frame == 1)
            HS_EXPECT_EQ(FeedbackWhiteBox::fills(feedback), fills_before);
        }
      }
      fx.advance_display();

      capture_frame<W, H>(fx, frames.emplace_back());

      np.time += np.speed;
    }
    return frames;
  };

  auto ref = run(false);
  auto got = run(true);
  for (int frame = 0; frame < FRAMES; ++frame) {
    HS_EXPECT_TRUE(std::any_of(ref[frame].begin(), ref[frame].end(),
                               [](const Pixel &p) { return !is_black(p); }));
    int mismatches = 0;
    for (size_t i = 0; i < ref[frame].size(); ++i)
      if (!(ref[frame][i] == got[frame][i]))
        ++mismatches;
    HS_EXPECT_EQ(mismatches, 0);
  }
}

/**
 * @brief Space warp whose longitudinal displacement oscillates across the
 *        ±W/2 wrap: theta += PI + 0.3*sin(theta). Adjacent coarse warp-field
 *        columns land on opposite wrap branches while the true (unwrapped)
 *        field stays smooth.
 * @param v Sample direction.
 * @return Shifted direction at the original latitude.
 */
inline math::Vector antipodal_ripple_warp(const math::Vector &v,
                                          const ::Feedback::Style &) {
  math::Spherical s(v);
  return math::Vector(
      math::Spherical(s.theta + math::PI_F + 0.3f * std::sin(s.theta), s.phi));
}

/**
 * @brief Verifies the warp-field bilerp stays on one wrap branch when the
 *        coarse taps straddle the ±W/2 cut.
 * @details The antipodal ripple makes the seam wrap flip sign between adjacent
 *          coarse columns while the true field is smooth; the tap re-centering
 *          must unify the four taps onto one branch. Compares the one-frame
 *          warp; column time is off.
 */
inline void test_feedback_flush_straddled_taps_stay_on_branch() {
  constexpr int W = 32, H = 16; // both divisible by the downsample (4)
  const ScopedTemporalSampling one_frame(false);
  hs_test::StubEffect fx(W, H);

  auto [style, pipe] = feedback_fixture<W, H>([&](::Feedback::Style &style) {
    style.space_fn = &antipodal_ripple_warp;
  });

  // Frame 1: seam-continuous longitude encoding becomes the "previous" frame.
  {
    Canvas c(fx);
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x) {
        float th = math::TWO_PI_F * x / W;
        c(x, y) = Pixel(
            static_cast<uint16_t>((std::cos(th) * 0.5f + 0.5f) * 65535.0f),
            static_cast<uint16_t>((std::sin(th) * 0.5f + 0.5f) * 65535.0f), 0);
      }
  }
  fx.advance_display();

  // Frame 2: empty buffer; flush pulls the warped prev frame into it.
  flush_once(fx, pipe);

  // Decode each pixel's sampled longitude and compare with the warp evaluated
  // directly. Interior rows avoid the pole rows, which hold one longitude, and
  // the polar rows, which use cap-plane offsets; the 2px tolerance covers the
  // coarse-grid bilerp and int16 quantization, while a cross-branch sweep is
  // off by ~W/4 at the straddle columns.
  float max_err = 0.0f;
  for (int y = 4; y < 12; ++y)
    for (int x = 0; x < W; ++x) {
      const Pixel &p = fx.get_pixel(x, y);
      float c = p.r / 65535.0f * 2.0f - 1.0f;
      float s = p.g / 65535.0f * 2.0f - 1.0f;
      float decoded_x = std::atan2(s, c) / math::TWO_PI_F * W;
      float th = math::TWO_PI_F * x / W;
      float expected_x =
          (th + math::PI_F + 0.3f * std::sin(th)) / math::TWO_PI_F * W;
      float d = std::fmod(decoded_x - expected_x, static_cast<float>(W));
      if (d > W * 0.5f)
        d -= W;
      if (d < -W * 0.5f)
        d += W;
      max_err = std::max(max_err, std::fabs(d));
    }
  HS_EXPECT_LT(max_err, 2.0f);
}

/** @brief Translucent feedback blends every resolved and infill pixel over its background. */
inline void test_feedback_translucent_flush_matches_opaque_blend() {
  constexpr int W = 32, H = 16;
  constexpr Pixel BACKGROUND(7000, 11000, 17000);
  const auto render = [&](float alpha, float pole_half_res, bool temporal) {
    reset_globals();
    const ScopedTemporalSampling sampling(temporal);
    ScopedArenaSplit split(4096, 131072, 131072);
    StubEffect effect(W, H);
    auto [style, pipeline] =
        feedback_fixture<W, H>([&](::Feedback::Style &style) {
          style.fade = 0.83f;
          style.pole_half_res = pole_half_res;
        });
    {
      Canvas canvas(effect);
      for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x)
          canvas(x, y) = Pixel(1000 + 900 * x, 2000 + 1100 * y,
                               3000 + 700 * ((x + y) % 13));
    }
    effect.advance_display();
    {
      Canvas canvas(effect);
      for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x)
          canvas(x, y) = BACKGROUND;
      (void)pipeline.begin_frame(canvas, alpha);
    }
    effect.advance_display();
    std::vector<Pixel> frame;
    capture_frame<W, H>(effect, frame);
    return frame;
  };
  for (bool temporal : {false, true}) {
    HS_CONTEXT("temporal", temporal);
    const auto opaque = render(1.0f, 0.0f, temporal);
    const auto translucent = render(0.5f, 0.0f, temporal);
    HS_EXPECT_TRUE(render(0.5f, 2.0f, temporal) == translucent);
    HS_EXPECT_SIZE_OR_RETURN(translucent, opaque.size());
    for (size_t i = 0; i < opaque.size(); ++i) {
      const Pixel expected = BACKGROUND.lerp16(opaque[i], frac_to_q16(0.5f));
      HS_EXPECT_EQ(translucent[i], expected);
    }
  }
}

/** @brief Captures custom feedback fades under an eighth-turn longitude
 * rotation. */
struct FeedbackFadeProbe {
  static inline std::vector<float> fades; ///< Observed fades in call order.
  /** @param point Sample direction.
   * @return Direction shifted by an eighth-turn in longitude. */
  static math::Vector warp(const math::Vector &point,
                           const ::Feedback::Style &) {
    const math::Spherical coordinates(point);
    return math::Vector(
        math::Spherical(coordinates.theta + math::PI_F / 4, coordinates.phi));
  }
  /** @param fade Feedback multiplier to record.
   * @return Gray pixel encoding the multiplier. */
  static Pixel color(const Pixel &, float fade, const ::Feedback::Style &) {
    fades.push_back(fade);
    const auto encoded = frac_to_q16(fade);
    return Pixel(encoded, encoded, encoded);
  }
};

/** @brief Custom feedback color receives the fade raised to source-read elapsed time. */
inline void test_feedback_custom_color_receives_elapsed_fade() {
  constexpr int W = 32, H = 16;
  using Table = Filter::Pixel::FeedbackFadeTable;
  for (bool temporal : {false, true}) {
    reset_globals();
    ScopedArenaSplit split(4096, 131072, 131072);
    const ScopedTemporalSampling sampling(temporal);
    StubEffect effect(W, H);
    auto [style, pipeline] =
        feedback_fixture<W, H>([&](::Feedback::Style &style) {
          style.fade = 0.8f;
          style.pole_half_res = 0;
          style.space_fn = &FeedbackFadeProbe::warp;
          style.color_fn = &FeedbackFadeProbe::color;
        });
    publish_solid(effect, Pixel(30000, 30000, 30000));
    FeedbackFadeProbe::fades.clear();
    {
      Canvas canvas(effect);
      (void)pipeline.begin_frame(canvas, 1.0f);
    }
    effect.advance_display();
    HS_EXPECT_GT(FeedbackFadeProbe::fades.size(), size_t{0});
    const float ELAPSED = 16.0f / (16.0f + 4.0f);
    const float quantized =
        std::round(ELAPSED * Table::STEPS_PER_FRAME) / Table::STEPS_PER_FRAME;
    const float expected =
        temporal ? std::pow(style.fade, quantized) : style.fade;
    HS_EXPECT_TRUE(std::any_of(
        FeedbackFadeProbe::fades.begin(), FeedbackFadeProbe::fades.end(),
        [&](float value) { return std::fabs(value - expected) < 1e-6f; }));
    HS_EXPECT_NEAR(effect.get_pixel(4, H / 2).r, frac_to_q16(expected), 1);
    if (!temporal)
      for (float value : FeedbackFadeProbe::fades)
        HS_EXPECT_EQ(value, style.fade);
  }
}

/** @brief X clips match a full warp within their band outside dense infill
 *         rows, which the clips leave unfiltered in longitude. */
inline void test_feedback_x_clips_match_full_frame() {
  constexpr int W = 64, H = 32;
  constexpr Pixel UNTOUCHED(1234, 5678, 9012);
  struct Frame {
    std::vector<Pixel> pixels;
    std::vector<bool> inside;
  };
  const auto render = [&](bool temporal, int first, int last, int y_begin,
                          int y_end, bool sparse = false) {
    reset_globals();
    const ScopedTemporalSampling sampling(temporal);
    ScopedArenaSplit split(16384, 131072, 131072);
    StubEffect effect(W, H);
    ::Feedback::Style style{};
    style.fade = 0.83f;
    style.downsample = 4;
    style.pole_half_res = 0;
    if (sparse)
      style.space_fn = &FeedbackFadeProbe::warp;
    Animation::NoiseParams noise;
    style.noise = &noise;
    style.sync_noise();
    Pipeline<W, H, Filter::Pixel::Feedback<W, H>> pipeline{
        Filter::Pixel::Feedback<W, H>(style)};
    auto &feedback = pipeline.get<Filter::Pixel::Feedback<W, H>>();
    feedback.init_storage(persistent_arena);
    {
      Canvas canvas(effect);
      for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x)
          if (!sparse || (x >= 10 && x <= 14))
            canvas(x, y) = Pixel(2000 + 600 * x, 3000 + 1000 * y,
                                 4000 + 300 * ((x + 3 * y) % 61));
    }
    effect.advance_display();
    const bool full = first == 0 && last == W;
    const bool single_row = y_end - y_begin == 1;
    if (single_row)
      effect.set_margin(0);
    if (!full)
      effect.set_clip(y_begin, y_end, first, last);
    Frame frame;
    {
      Canvas canvas(effect);
      const auto &clip = canvas.clip();
      if (!full)
        HS_EXPECT_EQ(clip.x_clip().wrap, first == 0 && !single_row);
      for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
          canvas(x, y) = UNTOUCHED;
          frame.inside.push_back(y >= clip.render_y_start() &&
                                 y < clip.render_y_end() &&
                                 !clip.x_clip().clipped(x));
        }
      {
        ScratchScope poison(scratch_arena_a);
        const size_t bytes =
            scratch_arena_a.get_capacity() - scratch_arena_a.get_offset();
        std::memset(scratch_arena_a.allocate_n<uint8_t>(bytes), 0xA5, bytes);
      }
      (void)pipeline.begin_frame(canvas, 1.0f);
      HS_EXPECT_EQ(FeedbackWhiteBox::fills(feedback), size_t(full && !sparse));
    }
    effect.advance_display();
    capture_frame<W, H>(effect, frame.pixels);
    return frame;
  };
  const auto sparse_full = render(false, 0, W, 0, H, true);
  const auto sparse_clip = render(false, 0, 8, 8, 24, true);
  bool lit = false;
  for (size_t i = 0; i < sparse_full.pixels.size(); ++i)
    if (sparse_clip.inside[i]) {
      lit |= sparse_full.pixels[i].r != 0;
      HS_EXPECT_EQ(sparse_clip.pixels[i], sparse_full.pixels[i]);
    }
  HS_EXPECT_TRUE(lit);
  for (bool temporal : {false, true}) {
    const auto full = render(temporal, 0, W, 0, H);
    for (const auto [y_begin, y_end] :
         {std::pair{0, 1}, std::pair{8, 24}, std::pair{H - 1, H}}) {
      for (const auto [first, last] : {std::pair{5, 21}, std::pair{0, 8}}) {
        const auto clipped = render(temporal, first, last, y_begin, y_end);
        HS_EXPECT_SIZE_OR_RETURN(clipped.pixels, full.pixels.size());
        size_t inside = 0, outside = 0;
        for (size_t i = 0; i < full.pixels.size(); ++i) {
          if (clipped.inside[i]) {
            ++inside;
            HS_EXPECT_EQ(clipped.pixels[i], full.pixels[i]);
          } else {
            ++outside;
            HS_EXPECT_EQ(clipped.pixels[i], UNTOUCHED);
          }
        }
        HS_EXPECT_GT(inside, size_t{0});
        HS_EXPECT_GT(outside, size_t{0});
      }
    }
  }
}

/** @brief Clipped column-time reconstruction preserves each arm's own lanes. */
inline void test_feedback_clipped_half_res_keeps_own_lanes() {
  constexpr int W = 64, H = 32, HALF = W / 2;
  std::array<Pixel, W> wrapping{};
  for (int x = 0; x < W; ++x)
    wrapping[x] = Pixel(x * 700, x * 100, x * 300);
  auto partner = [](Pixel a, Pixel b) {
    return Pixel((3 * a.r + b.r + 2) / 4, (3 * a.g + b.g + 2) / 4,
                 (3 * a.b + b.b + 2) / 4);
  };
  const auto before = wrapping;
  FeedbackWhiteBox::expand_clipped_row<W, H>(wrapping.data(), W - 1, 9);
  HS_EXPECT_EQ(wrapping[1], partner(before[0], before[2]));
  for (int x = 9; x < W - 1; ++x)
    HS_EXPECT_EQ(wrapping[x], before[x]);
  for (int begin : {26, 27}) {
    std::array<Pixel, W> row{};
    for (int x = 0; x < W; ++x)
      row[x] = Pixel(1000 + x * 200, 3000 + x * 100, 5000 + x * 50);
    const Pixel expected = partner(row[begin], row[begin + 2]);
    const Pixel first = row[HALF - 2], second = row[HALF - 1];
    FeedbackWhiteBox::expand_clipped_row<W, H>(row.data(), begin, HALF);
    HS_EXPECT_EQ(row[begin + 1], expected);
    HS_EXPECT_EQ(row[HALF - 2], first);
    HS_EXPECT_EQ(row[HALF - 1], second);
  }
}

} // namespace hs_test::filter_tests
