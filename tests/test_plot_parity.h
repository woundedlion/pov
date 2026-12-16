/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Render properties of the plot and scan filter-pipeline effects.
 */
#pragma once

#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <vector>

#include "core/render/spacetime.h"
#include "hardware/pov_segment_frame.h"
#include "hardware/pov_segment_map.h"
#include "targets/effects.h"
#include "tests/pixel_test_util.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

namespace hs_test {
namespace plot_parity_tests {

/** @brief Render width of every parity scenario. */
constexpr int PARITY_W = 288;
/** @brief Render height of every parity scenario. */
constexpr int PARITY_H = 144;
/** @brief Frames folded into each scenario's hash. */
constexpr int PARITY_FRAMES = 48;
/** @brief Fishbowl parity run length, including a saturated trail. */
constexpr int FISHBOWL_PARITY_FRAMES = 128;

/** @brief Largest relative energy gap between temporal and frame-end runs. */
constexpr double TEMPORAL_ENERGY_BAND = 0.3;
/** @brief Largest mean row and point-source column gap, in pixels. */
constexpr double TEMPORAL_CENTROID_BAND = 4.0;
/** @brief Largest share of displayed pixels a chunk-batched effect's clipped
 *  render may differ on: overlapping trails may stack in another order. */
constexpr double BATCHED_REORDER_SHARE = 0.001;

/** @brief Recorded parity run and its clipping policy. */
struct ParityRun : RenderRun {
  bool clipped = false; /**< Whether the segment clip applied. */
};

/**
 * @brief Renders one effect and keeps every displayed frame.
 * @tparam E Effect class template.
 * @tparam Frames Number of frames to render.
 * @param temporal Temporal sampling selection for the whole run.
 * @param segment_clipped Render one display segment's clip each frame, where
 *        the segmented driver clips the effect.
 * @return The run's frames and fold.
 */
template <template <int, int> class E, int Frames>
inline ParityRun render_run(bool temporal, bool segment_clipped) {
  reset_globals();
  Spacetime::set_flat_surface(!temporal);
  pin_frame_clock(0);
  E<PARITY_W, PARITY_H> effect;
  effect.init();
  ParityRun run;
  run.clipped = segment_clipped && pov::segment_clip_applies(effect);
  run.frames.reserve(static_cast<size_t>(Frames) * PARITY_W * PARITY_H);
  for (int f = 0; f < Frames; ++f) {
    if (run.clipped) {
      const ClipWindow clip = segment_window<PARITY_W, PARITY_H>(f);
      effect.set_clip(clip.y0, clip.y1, clip.x0, clip.x1);
    }
    pin_frame_clock(f);
    effect.draw_frame();
    effect.advance_display();
    record_frame<PARITY_W, PARITY_H>(run, effect);
  }
  Spacetime::set_flat_surface(false);
  hs::clear_mock_time();
  return run;
}

/**
 * @brief Distance between the energy-normalized circular column moments.
 * @param a Fingerprint with nonzero energy.
 * @param b Fingerprint with nonzero energy.
 * @return Euclidean distance between the moments.
 */
inline double column_moment_distance(const RenderFingerprint &a,
                                     const RenderFingerprint &b) {
  return std::hypot(a.column_cos / a.energy() - b.column_cos / b.energy(),
                    a.column_sin / a.energy() - b.column_sin / b.energy());
}

/** @brief Largest circular-moment gap corresponding to the column band. */
constexpr double TEMPORAL_COLUMN_MOMENT_BAND =
    2.0 * std::numbers::pi * TEMPORAL_CENTROID_BAND / PARITY_W;

/** @brief The column band treats the last and first columns as neighbors. */
inline void test_column_moment_wrap() {
  std::array<Pixel, PARITY_W> frame{};
  frame.back() = Pixel(255, 0, 0);
  RenderFold last_column;
  fold_frame(last_column, frame, PARITY_W);

  frame.back() = Pixel{};
  frame.front() = Pixel(255, 0, 0);
  RenderFold first_column;
  fold_frame(first_column, frame, PARITY_W);
  HS_EXPECT_LE(
      column_moment_distance(last_column.fingerprint, first_column.fingerprint),
      TEMPORAL_COLUMN_MOMENT_BAND);

  frame.front() = Pixel{};
  frame[4] = Pixel(255, 0, 0);
  RenderFold shifted;
  fold_frame(shifted, frame, PARITY_W);
  HS_EXPECT_GT(
      column_moment_distance(last_column.fingerprint, shifted.fingerprint),
      TEMPORAL_COLUMN_MOMENT_BAND);
}

/**
 * @brief Checks one effect's render properties across the parity scenarios.
 * @tparam E Effect class template.
 * @tparam Frames Number of frames per scenario.
 * @param name Effect name.
 * @param batched Whether the effect batches trail edges in a ColumnChunk, whose
 *        flush points, and so the stacking of overlapping trails, follow the
 *        clip.
 * @details Every scenario displays a lit pixel. The segment-clipped run equals
 *          the temporal run inside each frame's displayed window, which is a
 *          determinism check where no clip applies; a batched effect may
 *          differ on at most BATCHED_REORDER_SHARE of the displayed pixels.
 *          The temporal and frame-end runs agree in energy, mean row and
 *          circular column moment within coarse bands.
 *          With HS_PRINT_RENDER_HASHES set, each run's hash is printed for
 *          `tools/render_diff.sh`.
 */
template <template <int, int> class E, int Frames = PARITY_FRAMES>
inline void check_parity_properties(const char *name, bool batched = false) {
  HS_CONTEXT(name);
  const ParityRun temporal = render_run<E, Frames>(true, false);
  const ParityRun frame_end = render_run<E, Frames>(false, false);
  const ParityRun clipped = render_run<E, Frames>(true, true);
  expect_lit("temporal", temporal);
  expect_lit("frame_end", frame_end);
  expect_lit("clipped", clipped);
  const auto window = [&](int frame) {
    return clipped.clipped ? segment_window<PARITY_W, PARITY_H>(frame)
                           : ClipWindow{0, PARITY_H, 0, PARITY_W};
  };
  size_t displayed = 0;
  if (batched)
    for (int frame = 0; frame < clipped.recorded; ++frame) {
      const ClipWindow clip = window(frame);
      displayed += static_cast<size_t>(clip.y1 - clip.y0) * (clip.x1 - clip.x0);
    }
  const size_t allowed = static_cast<size_t>(BATCHED_REORDER_SHARE *
                                             static_cast<double>(displayed));
  expect_clip_matches_full<PARITY_W, PARITY_H>(name, temporal, clipped, window,
                                               allowed);

  const RenderFingerprint &t = temporal.fold.fingerprint;
  const RenderFingerprint &e = frame_end.fold.fingerprint;
  if (e.energy() != 0 && t.energy() != 0) {
    const double energy_gap = static_cast<double>(t.energy()) / e.energy() - 1;
    const double row_gap = static_cast<double>(t.row) / t.energy() -
                           static_cast<double>(e.row) / e.energy();
    HS_EXPECT_LE(std::abs(energy_gap), TEMPORAL_ENERGY_BAND);
    HS_EXPECT_LE(std::abs(row_gap), TEMPORAL_CENTROID_BAND);
    HS_EXPECT_LE(column_moment_distance(t, e), TEMPORAL_COLUMN_MOMENT_BAND);
  }

  print_render_hash(name, "temporal", temporal.fold.hash);
  print_render_hash(name, "frame_end", frame_end.fold.hash);
  print_render_hash(name, "clipped", clipped.fold.hash);
}

/**
 * @brief Each filter-pipeline effect is lit, clip-consistent and agrees
 *        coarsely between temporal and frame-end sampling.
 */
inline void test_filter_pipeline_effect_properties() {
  check_parity_properties<Comets>("Comets");
  check_parity_properties<DisplacementField>("DisplacementField");
  check_parity_properties<DreamBalls>("DreamBalls");
  check_parity_properties<Dynamo>("Dynamo");
  check_parity_properties<Fishbowl, FISHBOWL_PARITY_FRAMES>("Fishbowl");
  check_parity_properties<ForkFest>("ForkFest", true);
  check_parity_properties<FourStrokeStars>("FourStrokeStars");
  check_parity_properties<Galaxies>("Galaxies");
  check_parity_properties<GnomonicStars>("GnomonicStars");
  check_parity_properties<HankinSolids>("HankinSolids");
  check_parity_properties<HopfFibration>("HopfFibration", true);
  check_parity_properties<IslamicStars>("IslamicStars");
  check_parity_properties<MeshFeedback>("MeshFeedback");
  check_parity_properties<MindSplatter>("MindSplatter", true);
  check_parity_properties<MobiusRings>("MobiusRings");
  check_parity_properties<NeuralStorm>("NeuralStorm");
  check_parity_properties<PetalFlow>("PetalFlow");
  check_parity_properties<PlacedRingField>("PlacedRingField");
  check_parity_properties<Raymarch>("Raymarch");
  check_parity_properties<RingShower>("RingShower");
  check_parity_properties<RingSpin>("RingSpin");
  check_parity_properties<ShapeShifter>("ShapeShifter");
  check_parity_properties<Thrusters>("Thrusters");
}

/**
 * @brief Runs every plot parity test case.
 * @return The module's failure count.
 */
inline int run_plot_parity_tests() {
  hs_test::ModuleFixture fixture("plot_parity");
  HS_RUN(test_column_moment_wrap);
  HS_RUN(test_filter_pipeline_effect_properties);
  return fixture.result();
}

} // namespace plot_parity_tests
} // namespace hs_test
