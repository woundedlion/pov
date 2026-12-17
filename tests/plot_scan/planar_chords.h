/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief Polar-pole strokes and planar chord coverage against rasterized strokes.
 */

#include "tests/plot_scan/fixture.h"
#include "tests/plot_scan/raster_fixture.h"
#include "tests/plot_scan/sampling_fixture.h"

namespace hs_test {
namespace plot_scan_tests {

// ============================================================================
// Plot::PolarWalk — pole-chart strokes
// ============================================================================

/** @brief A near-pole segment wraps its negative column window. */
inline void test_polar_stroke_wraps_negative_column_window() {
  constexpr int W = 144, H = 72;
  struct Capture {
    bool reached_last = false;
    void plot_column_at(Canvas &, math::PixelCoords, int column, Pixel, float,
                        float, float) {
      HS_EXPECT_GE(column, 0);
      HS_EXPECT_LT(column, W);
      reached_last |= column == W - 1;
    }
  } sink;
  hs_test::StubEffect effect(W, H);
  math::TrigLUT<W, H>::init();
  Canvas canvas(effect);
  initialize_parity_frame<W, H>(canvas);
  for (const auto &edge : {std::array{math::PixelCoords{-8.0f, -0.01f},
                                      math::PixelCoords{8.0f, 0.3f}},
                           std::array{math::PixelCoords{-8.0f, -0.3f},
                                      math::PixelCoords{8.0f, 0.01f}}}) {
    const auto a = Plot::PolarAnchor::capture(edge[0], edge[0], edge[0]);
    const auto b = Plot::PolarAnchor::capture(edge[1], edge[1], edge[1]);
    Plot::PolarWalk<W, H>::draw(sink, canvas, a, b, true,
                                Color4(Pixel(65535, 65535, 65535), 0.8f),
                                Plot::SCREEN_STEP_PX);
  }
  HS_EXPECT_TRUE(sink.reached_last);
}

/** @brief The closed-form and sampled polar strokes deposit equal mass. */
inline void test_polar_stroke_mass_matches_sampled_path() {
  constexpr int W = 288, H = 144;
  struct Capture {
    float mass = 0.0f;
    void plot_column_at(Canvas &, math::PixelCoords p, int column, Pixel color,
                        float age, float alpha, float) {
      auto deposit = [this](float, float, const Pixel &, float, float tap) {
        mass += tap;
      };
      Filter::Screen::AntiAlias<W, H>::column_taps(p.x, p.y, color, age, alpha,
                                                   column, deposit);
    }
  };
  hs_test::StubEffect effect(W, H);
  math::TrigLUT<W, H>::init();
  Canvas canvas(effect);
  initialize_parity_frame<W, H>(canvas);
  const math::PixelCoords from{12.0f, -2.0f}, to{12.0f, 2.0f};
  const auto a = Plot::PolarAnchor::capture(from, from, from);
  const auto b = Plot::PolarAnchor::capture(to, to, to);
  auto stroke_mass = [&](bool balanced) {
    Capture sink;
    Plot::PolarWalk<W, H>::draw(sink, canvas, a, b, true,
                                Color4(Pixel(65535, 65535, 65535), 0.8f),
                                Plot::BALANCED_SCREEN_STEP_PX, balanced);
    return sink.mass;
  };
  const float reference = stroke_mass(true);
  HS_EXPECT_GT(reference, 0.0f);
  HS_EXPECT_NEAR(stroke_mass(false), reference, 0.03f * reference);
}

/** @brief Each shallow forward crossing receives a nonzero polar stroke tap. */
inline void test_polar_stroke_covers_shallow_crossings() {
  constexpr int W = 288, H = 144;
  struct Capture {
    std::array<bool, W> lit{};
    void plot_column_at(Canvas &, math::PixelCoords p, int column, Pixel color,
                        float age, float alpha, float) {
      auto deposit = [&](float, float, const Pixel &, float, float tap) {
        lit[column] |= tap > 0.0f;
      };
      // Include virtual rows beyond the first physical LED.
      const float row = p.y - math::DisplayGeometry<H>::NORTH_POLE_ROW;
      Filter::Screen::AntiAlias<W, H>::column_taps(p.x, row, color, age, alpha,
                                                   column, deposit);
    }
  };
  hs_test::StubEffect effect(W, H);
  math::TrigLUT<W, H>::init();
  Canvas canvas(effect);
  initialize_parity_frame<W, H>(canvas);
  constexpr float Y = 1.2f;
  for (const auto &[start, end] :
       {std::array{-3.0f, 3.0f}, std::array{0.1f, 3.0f},
        std::array{3.0f, 0.1f}}) {
    const math::PixelCoords from{start, Y}, to{end, Y};
    const auto a = Plot::PolarAnchor::capture(from, from, from);
    const auto b = Plot::PolarAnchor::capture(to, to, to);
    for (bool balanced : {false, true}) {
      const float step = balanced ? Plot::PlanarChords<W, H>::TARGET_STEP
                                  : Plot::BALANCED_SCREEN_STEP_PX;
      Capture sink;
      Plot::PolarWalk<W, H>::draw(sink, canvas, a, b, true,
                                  Color4(Pixel(65535, 65535, 65535), 0.8f),
                                  step, balanced);
      int crossed = 0;
      for (int column = 1; column < W / 2; ++column) {
        const double angle = column * math::RADIANS_PER_COLUMN<W>;
        const double x = Y / std::tan(angle);
        const double u = (x - start) / (end - start);
        // On y = Y, r = Y / sin(angle).
        const double slope =
            std::abs(x / std::sin(angle)) * math::RADIANS_PER_COLUMN<W>;
        if (u < 0.0 || u >= 1.0 || slope > 1.0)
          continue;
        ++crossed;
        HS_CONTEXT("column, balanced", column, balanced);
        HS_EXPECT_TRUE(sink.lit[column]);
      }
      HS_EXPECT_GT(crossed, 0);
    }
  }
}

/** @brief Stroke density cannot make polar samples exceed opaque coverage. */
inline void test_polar_stroke_alpha_is_bounded() {
  constexpr int W = 144, H = 72;
  HS_EXPECT_NEAR(Plot::stroke_sample_alpha(0.4f, 0.5f, 1.5f, false), 0.3f,
                 1e-6f);
  HS_EXPECT_EQ(Plot::stroke_sample_alpha(0.8f, 1.0f, 2.0f, true), 1.0f);
  struct Capture {
    int samples = 0;
    void plot_column_at(Canvas &, math::PixelCoords, int, Pixel, float,
                        float alpha, float) {
      ++samples;
      HS_EXPECT_GT(alpha, 0.0f);
      HS_EXPECT_LE(alpha, 1.0f);
    }
  };
  hs_test::StubEffect effect(W, H);
  math::TrigLUT<W, H>::init();
  Canvas canvas(effect);
  initialize_parity_frame<W, H>(canvas);
  for (bool balanced : {false, true}) {
    for (const auto &edge :
         {std::array{math::PixelCoords{8, -2}, math::PixelCoords{8, 2}},
          std::array{math::PixelCoords{2, 0}, math::PixelCoords{12, 1}},
          std::array{math::PixelCoords{-8, 1}, math::PixelCoords{8, 1}}}) {
      Capture sink;
      const auto a = Plot::PolarAnchor::capture(edge[0], edge[0], edge[0]);
      const auto b = Plot::PolarAnchor::capture(edge[1], edge[1], edge[1]);
      Plot::PolarWalk<W, H>::draw(sink, canvas, a, b, true,
                                  Color4(Pixel(65535, 65535, 65535), 0.8f),
                                  Plot::SCREEN_STEP_PX, balanced, 100.0f);
      HS_EXPECT_GT(sink.samples, 0);
    }
  }
}

// ============================================================================
// Plot::PlanarChords — chord-walked planar polylines
// ============================================================================

/**
 * @brief Strokes @p star into @p fx, through PlanarChords or, for the
 *        reference, a balanced Plot::rasterize of the same closed polyline.
 */
template <int W, int H>
inline std::vector<Pixel> render_planar_chord_star(hs_test::StubEffect &fx,
                                                   const PlanarShapeCase &star,
                                                   bool chords) {
  using Star = Plot::Star<Plot::PlanarProjection>;
  const math::Basis basis = math::make_basis(star.orientation, math::X_AXIS);
  const Color4 color(Pixel(65535, 65535, 65535), 0.3f);
  auto shader = [&](const math::Vector &, Fragment &f) { f.color = color; };
  {
    ScratchScope sc(plot_arena());
    Plot::PlanarChords<W, H> planar_chords;
    planar_chords.init_storage(plot_arena(), star.sides * 2);
    Fragments points;
    points.bind(plot_arena(), static_cast<size_t>(star.sides * 2 + 2));
    math::Basis projection_basis;
    const Render::Star shape(basis, star.radius, star.sides, star.phase);
    const math::Basis &planar_basis =
        *Plot::PlanarProjection::edge_basis(shape, projection_basis);
    Star::sample_chart_positions(points, planar_chords.chart_x(),
                                 planar_chords.chart_y(), shape,
                                 Star::radius_trig(star.radius),
                                 Star::step_trig(star.sides), planar_basis);
    for (int i = 0; i < star.sides * 2; ++i) {
      const float x = math::dot(points[i].pos, planar_basis.u);
      const float y = math::dot(points[i].pos, planar_basis.w);
      const float radial = hypotf(x, y);
      const float angle =
          atan2f(radial, math::dot(points[i].pos, planar_basis.v));
      HS_EXPECT_NEAR(planar_chords.chart_x()[i], x * angle / radial, 2e-5f);
      HS_EXPECT_NEAR(planar_chords.chart_y()[i], y * angle / radial, 2e-5f);
    }
    Filter::Screen::DirectAntiAliasSink<W, H> sink;
    Canvas canvas(fx);
    initialize_parity_frame<W, H>(canvas);
    sink.prepare(canvas);
    if (chords) {
      planar_chords.prepare(canvas.clip());
      planar_chords.draw_closed(sink, canvas, points, star.sides * 2,
                                planar_basis, color, shader);
    } else {
      Plot::rasterize<W, H, Plot::PLANAR_CHORD_RASTER_CONFIG>(
          sink, canvas, points, shader,
          {.projection = Plot::RasterProjection::planar(planar_basis),
           .omit_end = true,
           .balanced_sampling = true});
    }
  }
  fx.advance_display();
  std::vector<Pixel> frame(static_cast<size_t>(W) * H);
  hs_test::capture_frame<W, H>(fx, frame);
  return frame;
}

/** @brief Checks bidirectional coverage and energy within the permitted drift. */
template <int W, int H>
inline void expect_covered_within_one_pixel(const std::vector<Pixel> &reference,
                                            const std::vector<Pixel> &candidate,
                                            int y0, int y1, int x0, int x1,
                                            int pole_rows, double max_drift) {
  uint64_t reference_energy = 0, candidate_energy = 0;
  for (int y = y0; y < y1; ++y)
    for (int x = x0; x < x1; ++x) {
      const size_t i = static_cast<size_t>(y) * W + x;
      const Pixel &p = reference[i];
      const Pixel &q = candidate[i];
      reference_energy += pixel_energy(p);
      candidate_energy += pixel_energy(q);
    }
  const auto qualifies = [](const Pixel &p) {
    return pixel_energy(p) >= 12288;
  };
  const auto lit = [](const Pixel &p) { return !is_black(p); };
  const size_t uncovered = pixels_without_lit_neighbor<W, H>(
      reference, candidate, qualifies, lit, y0, y1, x0, x1, pole_rows);
  const size_t stray = pixels_without_lit_neighbor<W, H>(
      candidate, reference, qualifies, lit, y0, y1, x0, x1, pole_rows);
  HS_EXPECT_EQ(uncovered, size_t{0});
  HS_EXPECT_EQ(stray, size_t{0});
  if (reference_energy == 0) {
    HS_EXPECT_EQ(candidate_energy, uint64_t{0});
    return;
  }
  const double drift = std::fabs(static_cast<double>(candidate_energy) -
                                 static_cast<double>(reference_energy)) /
                       static_cast<double>(reference_energy);
  HS_EXPECT_LT(drift, max_drift);
}

/** @brief Stars away from the poles, near a pole, and past the equator. */
inline std::array<PlanarShapeCase, 4> planar_chord_stars() {
  return {{
      {math::Quaternion(0.81f, 0.32f, -0.29f, 0.39f).normalized(), 0.45f, 7,
       0.3f},
      {math::Quaternion(0.72f, -0.41f, 0.18f, 0.53f).normalized(), 0.8f, 5,
       1.1f},
      {math::make_rotation(math::X_AXIS, math::Y_AXIS), 0.12f, 7, 0.6f},
      {math::Quaternion(0.93f, -0.11f, 0.24f, 0.25f).normalized(), 1.35f, 9,
       2.0f},
  }};
}

/**
 * @brief Verifies PlanarChords strokes a star as bright as the balanced
 *        adaptive walk and retains bright reference coverage within one pixel.
 */
inline void test_planar_chords_match_rasterize_brightness() {
  constexpr int W = 288, H = 144;
  hs_test::StubEffect fx(W, H);
  for (const PlanarShapeCase &star : planar_chord_stars()) {
    const auto reference = render_planar_chord_star<W, H>(fx, star, false);
    const auto chords = render_planar_chord_star<W, H>(fx, star, true);
    HS_EXPECT_GT(frame_energy(reference), uint64_t{0});
    expect_covered_within_one_pixel<W, H>(reference, chords, 0, H, 0, W, 0,
                                          0.027);
  }
}

/** @brief What one band-split render of a flower produced. */
struct BandSplitFrame {
  std::vector<Pixel> pixels;
  size_t skipped_edges = 0; /**< Split edges flagged invisible. */
};

/**
 * @brief Rasterizes @p flower into @p fx, whole or through PlanarBandSplit
 *        against the clip @p clip.
 */
template <int W, int H>
inline BandSplitFrame
render_band_split_flower(hs_test::StubEffect &fx, const PlanarShapeCase &flower,
                         const ClipRegion &clip, bool split) {
  constexpr int PIECES = 8;
  const math::Basis basis = math::make_basis(flower.orientation, math::X_AXIS);
  const math::Basis planar_basis = Plot::planar_chart_basis(
      math::get_antipode(basis, flower.radius).first.v);
  auto shader = white_shader(0.3f);
  fx.set_clip(clip.y_start, clip.y_end, clip.x_start, clip.x_end);
  BandSplitFrame frame;
  {
    ScratchScope sc(plot_arena());
    const int edges = flower.sides * 2;
    const int max_points =
        Plot::PlanarBandSplit<W, H>::max_points(edges, PIECES);
    Plot::PlanarBandSplit<W, H> band_split;
    band_split.init_storage(plot_arena(), max_points);
    Fragments ring;
    ring.bind(plot_arena(), static_cast<size_t>(edges + 1));
    Plot::Flower::sample(
        ring, Render::Flower(basis, flower.radius, flower.sides, flower.phase));
    Filter::Screen::DirectAntiAliasSink<W, H> sink;
    Canvas canvas(fx);
    initialize_parity_frame<W, H>(canvas);
    sink.prepare(canvas);
    constexpr Plot::RasterConfig CONFIG{
        .single_pass = true,
        .derive_planar_arc_registers = false,
        .interpolate_registers = false,
        .sampling_policy = Plot::RasterSamplingPolicy::SELECTABLE};
    if (split) {
      Fragments path;
      path.bind(plot_arena(), static_cast<size_t>(max_points));
      const auto flags =
          band_split.split(path, ring, edges, PIECES, planar_basis,
                           Plot::ClipBand<W, H>::of(canvas.clip()));
      for (uint8_t flag : flags)
        frame.skipped_edges += flag == 0;
      Plot::rasterize<W, H, CONFIG>(
          sink, canvas, path, shader,
          {.projection = Plot::RasterProjection::planar(planar_basis, flags),
           .omit_end = true});
    } else {
      Plot::rasterize<W, H, CONFIG>(
          sink, canvas, ring, shader,
          {.projection = Plot::RasterProjection::planar(planar_basis),
           .omit_end = true});
    }
  }
  fx.advance_display();
  frame.pixels.resize(static_cast<size_t>(W) * H);
  hs_test::capture_frame<W, H>(fx, frame.pixels);
  return frame;
}

/**
 * @brief Verifies a band-split flower draws each quadrant as the whole flower
 *        does: the same strokes within one pixel, with pieces that
 *        cannot reach the band skipped.
 */
inline void test_planar_band_split_matches_whole_polyline() {
  constexpr int W = 288, H = 144;
  constexpr int POLE_ROWS = 3;
  hs_test::StubEffect fx(W, H);
  const ClipRegion FULL{0, H, 0, W, 1, W, H};
  const std::array<PlanarShapeCase, 4> flowers = {{
      {math::Quaternion(0.81f, 0.32f, -0.29f, 0.39f).normalized(), 0.6f, 3,
       0.4f},
      {math::Quaternion(0.72f, -0.41f, 0.18f, 0.53f).normalized(), 1.2f, 3,
       1.3f},
      {math::make_rotation(math::X_AXIS, math::Y_AXIS), 0.9f, 5, 0.2f},
      {math::Quaternion(0.93f, -0.11f, 0.24f, 0.25f).normalized(), 1.6f, 4,
       2.1f},
  }};
  size_t skipped = 0;
  for (const PlanarShapeCase &flower : flowers) {
    const auto whole =
        render_band_split_flower<W, H>(fx, flower, FULL, false).pixels;
    HS_EXPECT_GT(frame_energy(whole), uint64_t{0});
    for (const auto &q : quadrant_clips<W, H>()) {
      const ClipRegion clip{q[0], q[1], q[2], q[3], 1, W, H};
      const auto tile = render_band_split_flower<W, H>(fx, flower, clip, true);
      skipped += tile.skipped_edges;
      expect_covered_within_one_pixel<W, H>(whole, tile.pixels, clip.y_start,
                                            clip.y_end, clip.x_start,
                                            clip.x_end, POLE_ROWS, 0.035);
    }
  }
  HS_EXPECT_GT(skipped, size_t{0});
}

/**
 * @brief Verifies PlanarChords' band-split pole runs draw each quadrant as the
 *        whole stroke does, within one pixel.
 */
inline void test_planar_chords_pole_split_matches_whole_star() {
  constexpr int W = 288, H = 144;
  constexpr int POLE_ROWS = 3;
  hs_test::StubEffect fx(W, H);
  constexpr auto QUADRANTS = quadrant_clips<W, H>();
  const std::array<PlanarShapeCase, 5> stars = {{
      {math::make_rotation(math::X_AXIS, math::Y_AXIS), 0.12f, 7, 0.6f},
      {math::make_rotation(math::X_AXIS, math::Y_AXIS), 0.35f, 7, 1.7f},
      {math::make_rotation(math::X_AXIS, -math::Y_AXIS), 0.22f, 5, 0.9f},
      {math::Quaternion(0.72f, -0.41f, 0.18f, 0.53f).normalized(), 1.8f, 7,
       2.4f},
      {math::Quaternion(0.93f, -0.11f, 0.24f, 0.25f).normalized(), 0.3f, 9,
       0.2f},
  }};
  ScopedPoleRunSplit split_scope(true);
  size_t split_changed = 0;
  for (const PlanarShapeCase &star : stars) {
    fx.set_clip(0, H, 0, W);
    const auto whole = render_planar_chord_star<W, H>(fx, star, true);
    for (const auto &q : QUADRANTS) {
      fx.set_clip(q[0], q[1], q[2], q[3]);
      const auto unsplit = [&] {
        ScopedPoleRunSplit scope(false);
        return render_planar_chord_star<W, H>(fx, star, true);
      }();
      const auto tile = render_planar_chord_star<W, H>(fx, star, true);
      for (int y = q[0]; y < q[1]; ++y)
        for (int x = q[2]; x < q[3]; ++x) {
          const size_t i = static_cast<size_t>(y) * W + x;
          split_changed += !(tile[i] == unsplit[i]);
        }
      expect_covered_within_one_pixel<W, H>(whole, tile, q[0], q[1], q[2], q[3],
                                            POLE_ROWS, 0.005);
    }
  }
  HS_EXPECT_GT(split_changed, size_t{0});
}

} // namespace plot_scan_tests
} // namespace hs_test
