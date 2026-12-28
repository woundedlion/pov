/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Clipped-tile parity for the ShapeShifter oracle: a mosaic of segment renders
 * must reproduce the unclipped frame pixel for pixel. The candidate Flower's
 * band split cuts at clip-dependent points, so its tiles use an energy and
 * coverage budget. Exact parity runs with Plot::PlanarChords' pole-run split off.
 *
 * Parity holds only under IEEE: under -ffast-math the clipped and unclipped
 * planar samplers reassociate differently and can move a whole splat.
 */
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

#include "tests/pole_run_test_util.h"
#include "tests/shapeshifter_oracle/context.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

namespace hs_test {
namespace shapeshifter_tiles_tests {

using namespace hs_test::shapeshifter_oracle_tests;

inline void copy_clip(OracleFrame &destination, const OracleFrame &source,
                      const ClipWindow &clip) {
  for (int y = clip.y0; y < clip.y1; ++y)
    for (int x = clip.x0; x < clip.x1; ++x)
      destination.pixels[static_cast<size_t>(y) * ORACLE_W + x] =
          source.at(x, y);
}

inline constexpr ClipWindow QUADRANTS[] = {
    {0, ORACLE_H / 2, 0, ORACLE_W / 2},
    {0, ORACLE_H / 2, ORACLE_W / 2, ORACLE_W},
    {ORACLE_H / 2, ORACLE_H, 0, ORACLE_W / 2},
    {ORACLE_H / 2, ORACLE_H, ORACLE_W / 2, ORACLE_W}};

/** @brief Compares each timed segment with its full-frame pixels.
 * @param state Full-canvas contour stack.
 * @param step Waveform phase advance per frame. */
inline void expect_timed_tiles_match(OracleState state, float step) {
  HS_CONTEXT("shape", static_cast<int>(state.shape));
  const TimedContourRenderOptions options{.step = step};
  const auto full = render_timed_contours(state, options);
  double energy = 0;
  for (float luminance : full)
    energy += luminance;
  HS_EXPECT_GT(energy, 0.0);
  for (const auto &clip : QUADRANTS) {
    state.clip = clip;
    const auto tile = render_timed_contours(state, options);
    for (int y = clip.y0; y < clip.y1; ++y)
      for (int x = clip.x0; x < clip.x1; ++x)
        HS_EXPECT_NEAR(tile[y * ORACLE_W + x], full[y * ORACLE_W + x], 1e-5f);
  }
}

/** @brief Timed contour stacks agree across segment clips. */
inline void test_timed_tiles_match_full_frame() {
  for (size_t i = 0; i < ShapeShifterWhiteBox::PRESET_COUNT; ++i) {
    if (ShapeShifterWhiteBox::preset_is_surface(i))
      continue;
    HS_CONTEXT("preset", static_cast<int>(i + 1));
    expect_timed_tiles_match(preset_state(i), preset_phase_step(i));
  }
  OracleState state;
  state.shape = OracleEffect::ShapeType::SPHERICAL_STAR;
  state.count = 24;
  state.sides = 5;
  expect_timed_tiles_match(state, 0.016f);
  state.shape = OracleEffect::ShapeType::PLANAR_POLYGON;
  state.count = 16;
  expect_timed_tiles_match(state, 0.016f);
}

/** @brief Compares stitched tiles with a full render.
 * @param approximate Applies energy and coverage budgets instead of exact parity.
 */
template <typename Render>
inline void expect_mosaic_matches(OracleState state, Render render,
                                  std::span<const ClipWindow> clips,
                                  bool approximate = false) {
  const OracleFrame full = render_oracle_frame(state, render);
  OracleFrame tiled;
  tiled.pixels.resize(static_cast<size_t>(ORACLE_W) * ORACLE_H);
  for (const ClipWindow &clip : clips) {
    state.clip = clip;
    copy_clip(tiled, render_oracle_frame(state, render), clip);
  }
  if (approximate) {
    const uint64_t energy = frame_energy(full);
    HS_EXPECT_GT(energy, uint64_t{0});
    HS_EXPECT_LT(energy_drift(energy, frame_energy(tiled)), 0.035);
    const auto uncovered = pixels_without_lit_neighbor<ORACLE_W, ORACLE_H>(
        full.pixels, tiled.pixels, pixel_is_bright, pixel_has_coverage);
    const auto ghosts = pixels_without_lit_neighbor<ORACLE_W, ORACLE_H>(
        tiled.pixels, full.pixels, pixel_is_bright, pixel_has_coverage);
    HS_EXPECT_EQ(uncovered, size_t{0});
    HS_EXPECT_EQ(ghosts, size_t{0});
    return;
  }
  const FrameErrorStats error = compare_buffers(full.pixels, tiled.pixels);
  HS_EXPECT_GT(frame_energy(full), uint64_t{0});
  HS_EXPECT_TRUE(error.exact());
  HS_EXPECT_EQ(error.different_pixels, size_t{0});
  HS_EXPECT_EQ(error.total_absolute_error, uint64_t{0});
}

template <typename Render>
inline void
expect_segment_tiles_reconstruct_full_frame(Render render,
                                            bool band_split_flower) {
  const auto matrix = shape_function_matrix();
  for (int shape = 0; shape < 5; ++shape) {
    OracleState state = matrix[shape * 4 + shape % 4];
    state.orientation = math::Quaternion();
    expect_mosaic_matches(state, render, QUADRANTS,
                          band_split_flower &&
                              state.shape == OracleEffect::ShapeType::FLOWER);
  }
}

/** @brief Segment tile mosaics reproduce the full-frame contour render. */
inline void test_segment_tiles_reconstruct_full_frame() {
  ScopedPoleRunSplit scope(false);
  expect_segment_tiles_reconstruct_full_frame(reference_renderer(), false);
  expect_segment_tiles_reconstruct_full_frame(candidate_renderer(), true);

  OracleState state;
  state.shape = OracleEffect::ShapeType::PLANAR_STAR;
  state.function = OracleEffect::PhaseFunction::SINE;
  state.count = 144;
  state.sides = 7;
  state.phase = 0.37f;
  state.alpha = 0.274f;
  state.orientation =
      math::Quaternion(0.81f, 0.32f, -0.29f, 0.39f).normalized();
  expect_mosaic_matches(state, candidate_renderer(), QUADRANTS);
  state.phase = 0.125f;
  state.orientation = math::make_rotation(math::X_AXIS, math::Y_AXIS);
  expect_mosaic_matches(state, candidate_renderer(), QUADRANTS);

  state.force_contours = true;
  state.count = 288;
  state.spacing = OracleEffect::RadiusSpacing::SCREEN_BALANCED;
  state.phase = 0.249f;
  expect_mosaic_matches(state, candidate_renderer(), QUADRANTS);
  state.orientation =
      math::Quaternion(0.72f, -0.41f, 0.18f, 0.53f).normalized();
  expect_mosaic_matches(state, candidate_renderer(), QUADRANTS);
}

/**
 * @brief Pins the star cap's azimuthal cull against narrow column clips.
 * @details Full-height W/4 columns leave only the azimuthal bound deciding
 * visibility.
 */
inline void test_star_azimuthal_cull_spans_narrow_columns() {
  ScopedPoleRunSplit scope(false);
  const ClipWindow COLUMNS[] = {{0, ORACLE_H, 0, ORACLE_W / 4},
                                {0, ORACLE_H, ORACLE_W / 4, ORACLE_W / 2},
                                {0, ORACLE_H, ORACLE_W / 2, 3 * ORACLE_W / 4},
                                {0, ORACLE_H, 3 * ORACLE_W / 4, ORACLE_W}};
  const std::array<math::Quaternion, 4> orientations = {{
      math::Quaternion(),
      math::make_rotation(math::X_AXIS, math::Z_AXIS),
      math::Quaternion(0.81f, 0.32f, -0.29f, 0.39f).normalized(),
      math::Quaternion(0.72f, -0.41f, 0.18f, 0.53f).normalized(),
  }};
  const std::array<float, 4> PHASES = {{0.0f, 0.37f, 0.5f, 0.83f}};

  for (size_t i = 0; i < orientations.size(); ++i) {
    OracleState state;
    state.shape = OracleEffect::ShapeType::PLANAR_STAR;
    state.function = OracleEffect::PhaseFunction::SINE;
    state.count = 144;
    state.sides = 7;
    state.phase = PHASES[i];
    state.alpha = 0.274f;
    state.orientation = orientations[i];

    expect_mosaic_matches(state, candidate_renderer(), COLUMNS);
  }
}

/** @brief Split pole runs keep tiled energy and coverage within budget. */
inline void test_split_pole_runs_tiles_within_energy_budget() {
  ScopedPoleRunSplit scope(true);
  OracleState state;
  state.force_contours = true;
  state.shape = OracleEffect::ShapeType::PLANAR_STAR;
  state.count = 288;
  state.sides = 7;
  state.alpha = 0.274f;
  state.spacing = OracleEffect::RadiusSpacing::SCREEN_BALANCED;
  state.phase = 0.249f;
  state.orientation = math::make_rotation(math::X_AXIS, math::Y_AXIS);
  expect_mosaic_matches(state, candidate_renderer(), QUADRANTS, true);
}

/**
 * @brief Module entry point for the clipped-tile parity sweeps.
 * @return Module result code from hs_test::end_module (0 on success).
 */
inline int run_shapeshifter_tiles_tests() {
  ModuleFixture fixture("shapeshifter_tiles");
  HS_RUN(test_segment_tiles_reconstruct_full_frame);
  HS_RUN(test_star_azimuthal_cull_spans_narrow_columns);
  HS_RUN(test_split_pole_runs_tiles_within_energy_budget);
  HS_RUN(test_timed_tiles_match_full_frame);
  return fixture.result();
}

} // namespace shapeshifter_tiles_tests
} // namespace hs_test
