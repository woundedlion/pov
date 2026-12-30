/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * MindSplatter white-box invariants, on the effects module's render fixtures.
 */
#pragma once

#include "core/math/mobius.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <span>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "tests/fd_capture_util.h"
#include "tests/mindsplatter_whitebox.h"
#include "tests/pixel_test_util.h"
#include "tests/effects/fixture.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

namespace hs_test {
namespace mindsplatter_tests {

using namespace hs_test::effects_tests;

/**
 * @brief Each frame's warp interval runs from the previous committed endpoint
 * to the frame's controls in both sampling modes, follows the translation
 * geodesic, and starts unset in a replacement effect.
 */
inline void test_mindsplatter_warp_interval() {
  using WB = MindSplatterWhiteBox;
  const ScopedTemporalSampling timed(true);
  for (int instance = 0; instance < 2; ++instance) {
    reset_globals();
    MindSplatter<SMALL_W, SMALL_H> effect;
    effect.init();
    HS_EXPECT_FALSE(WB::warp_ready(effect));
    WB::start_warp(effect);
    bool moved = false;
    math::Complex previous{};
    for (int frame = 0; frame < 6; ++frame) {
      HS_CONTEXT("frame", frame);
      Spacetime::set_flat_surface(frame == 2 || frame == 3);
      draw_pinned_frame(effect, frame);
      const auto &placement = WB::warp_placement(effect);
      HS_EXPECT_TRUE(WB::warp_ready(effect));
      HS_EXPECT_EQ(placement.end().b, WB::warp(effect));
      const math::Complex start =
          math::mobius_translation(placement.interval().from);
      const math::Complex end = math::mobius_translation(placement.end());
      if (frame == 0) {
        HS_EXPECT_TRUE(placement.interval().still);
      } else {
        HS_EXPECT_NEAR(start.re, previous.re, 1e-6f);
        HS_EXPECT_NEAR(start.im, previous.im, 1e-6f);
      }
      moved = moved || !placement.interval().still;
      for (float t : {0.0f, 0.25f, 0.5f, 1.0f}) {
        const math::Complex expected(start.re + (end.re - start.re) * t,
                                     start.im + (end.im - start.im) * t);
        const math::Complex offset =
            math::mobius_translation(placement.interval().sample(t));
        HS_EXPECT_NEAR(offset.re, expected.re, 2e-6f);
        HS_EXPECT_NEAR(offset.im, expected.im, 2e-6f);
        if (Spacetime::flat_surface())
          HS_EXPECT_TRUE(
              math::mobius_identical(placement.params_at(t), placement.end()));
        const auto placed = placement.at(t);
        const math::Vector p = math::Vector(0.4f, -0.3f, 0.87f).normalized();
        HS_EXPECT_VEC(placed.to_local(placed.to_display(p)), p, 2e-5f);
      }
      previous = end;
    }
    HS_EXPECT_TRUE(moved);
    hs::clear_mock_time();
  }
}

/**
 * @brief A warp episode leaves the identity and returns to it through
 * contiguous intervals, after which the interval holds still.
 */
inline void test_mindsplatter_warp_episode_interval() {
  using WB = MindSplatterWhiteBox;
  constexpr int EPISODE_FRAMES = MindSplatter<SMALL_W, SMALL_H>::WARP_FRAMES;
  const ScopedTemporalSampling timed(true);
  reset_globals();
  MindSplatter<SMALL_W, SMALL_H> effect;
  effect.init();
  draw_pinned_frame(effect, 0);
  const auto &placement = WB::warp_placement(effect);
  HS_EXPECT_TRUE(placement.interval().still);
  HS_EXPECT_TRUE(math::mobius_identical(placement.end(), math::MobiusParams()));
  WB::start_warp(effect);
  math::Complex previous{};
  float peak = 0.0f;
  int moving = 0;
  for (int frame = 1; frame <= EPISODE_FRAMES + 4; ++frame) {
    HS_CONTEXT("frame", frame);
    draw_pinned_frame(effect, frame);
    const math::Complex start =
        math::mobius_translation(placement.interval().from);
    HS_EXPECT_NEAR(start.re, previous.re, 1e-6f);
    HS_EXPECT_NEAR(start.im, previous.im, 1e-6f);
    previous = math::mobius_translation(placement.end());
    peak = fmaxf(peak, previous.magnitude());
    moving += placement.interval().still ? 0 : 1;
    if (frame > EPISODE_FRAMES + 1) {
      HS_EXPECT_TRUE(placement.interval().still);
      HS_EXPECT_LT(previous.magnitude(), 1e-5f);
    }
  }
  HS_EXPECT_GT(peak, 0.1f);
  HS_EXPECT_GE(moving, EPISODE_FRAMES - 1);
  hs::clear_mock_time();
}

/** @brief A skipped draw reaches the same timed image as consecutive draws. */
inline void test_mindsplatter_skipped_draws_match() {
  using WB = MindSplatterWhiteBox;
  constexpr uint32_t DUE_FRAME = 40;
  const ScopedTemporalSampling temporal(true);
  auto render = [](bool skip) {
    reset_globals();
    pin_frame_clock(0);
    MindSplatter<SMALL_W, SMALL_H> effect;
    effect.init();
    WB::start_warp(effect);
    for (uint32_t frame = 1; frame <= DUE_FRAME; ++frame) {
      if (skip && (frame == DUE_FRAME - 2 || frame == DUE_FRAME - 1))
        continue;
      pin_frame_clock(static_cast<int>(frame - 1));
      effect.set_scheduled_frame(frame);
      effect.draw_frame();
      effect.advance_display();
    }
    HS_EXPECT_EQ(Timeline::frame(), DUE_FRAME);
    hs::clear_mock_time();
    const auto &placement = WB::warp_placement(effect);
    std::vector<Pixel> pixels;
    capture_frame<SMALL_W, SMALL_H>(effect, pixels);
    return std::tuple(std::move(pixels), placement.interval().from,
                      placement.end());
  };
  const auto [expected, expected_start, expected_end] = render(false);
  const auto [recovered, recovered_start, recovered_end] = render(true);
  HS_EXPECT_GT(count_lit(expected), 0u);
  HS_EXPECT_TRUE(expected == recovered);
  HS_EXPECT_TRUE(math::mobius_identical(expected_start, recovered_start));
  HS_EXPECT_TRUE(math::mobius_identical(expected_end, recovered_end));
  HS_EXPECT_FALSE(math::mobius_identical(expected_start, expected_end));
}

/**
 * @brief Profile selection installs the requested preset, pauses it, and
 * prints its index.
 */
inline void test_mindsplatter_profile_selects_initialized_preset() {
  reset_globals();
  using MS = MindSplatter<96, 20>;
  MS effect;
  effect.init();
  constexpr size_t INDEX = MS::authored_preset_count() - 1;
  const auto log = capture_stdout([&] { effect.profile_select_preset(INDEX); });
  HS_EXPECT_TRUE(log.has_value());
  if (log) {
    char marker[64];
    std::snprintf(marker, sizeof(marker), "Profile preset: %zu/%zu", INDEX,
                  MS::authored_preset_count());
    HS_EXPECT_EQ(log->rfind(marker, 0), size_t{0});
  }
  HS_EXPECT_EQ(effect.getPresetIndex(), INDEX);
  HS_EXPECT_TRUE(effect.animations_paused());
}

struct FrameRun {
  std::vector<Pixel> pixels;
  std::vector<uint16_t> active;
};

template <int W, int H, int FRAMES, typename Toggle>
std::array<FrameRun, 2> render_toggled(bool flat, Toggle toggle) {
  std::array<FrameRun, 2> runs;
  for (int reference = 0; reference < 2; ++reference) {
    reset_globals();
    const ScopedTemporalSampling sampling(!flat);
    pin_frame_clock(0);
    auto &run = runs[reference];
    run.pixels.reserve(static_cast<size_t>(W) * H * FRAMES);
    run.active.reserve(FRAMES);
    MindSplatter<W, H> effect;
    effect.init();
    toggle(effect, reference != 0);
    for (int frame = 0; frame < FRAMES; ++frame) {
      hs_test::draw_pinned_frame(effect, frame);
      run.active.push_back(MindSplatterWhiteBox::active_particles(effect));
      append_window_pixels(effect, {0, H, 0, W}, run.pixels);
    }
  }
  hs::clear_mock_time();
  return runs;
}

/** @brief Verifies MindSplatter's Platonic emitter/dual-attractor selector. */
inline void test_mindsplatter_base_mesh_selector() {
  using MS = MindSplatter<SMALL_W, SMALL_H>;
  using WB = MindSplatterWhiteBox;
  reset_globals();

  MS effect;
  effect.init();

  HS_REQUIRED_PARAM(base_mesh, effect, "Base Mesh");

  HS_EXPECT_EQ(base_mesh->option_count, 5);
  HS_EXPECT_TRUE(base_mesh->animated);
  uint32_t preset_meshes = 0;
  for (size_t i = 0; i < effect.getPresetCount(); ++i) {
    const auto mesh = static_cast<int>(WB::preset_base_mesh(effect, i));
    HS_EXPECT_TRUE(mesh >= 0 && mesh < base_mesh->option_count);
    if (mesh >= 0 && mesh < 32)
      preset_meshes |= 1u << mesh;
  }
  HS_EXPECT_GT(std::popcount(preset_meshes), 1);

  const auto select = [&](MS::BaseMesh mesh, size_t emitters, size_t attractors,
                          size_t face_size) {
    HS_CONTEXT("mesh", static_cast<int>(mesh));
    HS_EXPECT_EQ(effect.updateParameter("Base Mesh", static_cast<float>(mesh)),
                 ParamSetResult::APPLIED);
    effect.draw_frame();
    effect.advance_display();
    HS_EXPECT_EQ(WB::active_base_mesh(effect), mesh);
    HS_EXPECT_EQ(WB::active_emitters(effect), emitters);
    HS_EXPECT_EQ(WB::active_attractors(effect), attractors);
    for (size_t i = 0; i < WB::active_attractors(effect); ++i) {
      HS_CONTEXT("attractor", i);
      const auto attractor = WB::attractor_position(effect, i);
      const auto alignment = [&](size_t j) {
        return math::dot(attractor, WB::emitter_position(effect, j));
      };
      float best = -1.0f;
      for (size_t j = 0; j < WB::active_emitters(effect); ++j)
        best = std::max(best, alignment(j));
      size_t nearest = 0;
      for (size_t j = 0; j < WB::active_emitters(effect); ++j)
        if (alignment(j) >= best - 1e-5f)
          ++nearest;
      HS_EXPECT_EQ(nearest, face_size);
    }
  };

  select(MS::BaseMesh::TETRAHEDRON, 4, 4, 3);
  select(MS::BaseMesh::CUBE, 8, 6, 4);
  select(MS::BaseMesh::OCTAHEDRON, 6, 8, 3);
  select(MS::BaseMesh::DODECAHEDRON, 20, 12, 5);
  select(MS::BaseMesh::ICOSAHEDRON, 12, 20, 3);
}

/** @brief A captured head stays within its warped motion bound at the pole. */
inline void test_mindsplatter_captured_head_motion() {
  using WB = MindSplatterWhiteBox;
  reset_globals();
  WB::MS effect;
  effect.init();
  const auto source = WB::captured_head_path(effect);
  HS_EXPECT_GT(source(1.0f).x, 0.0f);
  HS_EXPECT_LT(source(0.0f).x, 0.0f);
  math::MobiusParams warp;
  warp.b = math::Complex(math::INV_SQRT_2, 0.0f);
  // A translation by 1/sqrt(2) stretches spherical distances by at most two.
  constexpr float MOTION = 2.0f * Animation::MAX_ROTATION_STEP<288>;
  const auto end = math::mobius_transform(source(0.0f), warp);
  for (int i = 1; i <= 100; ++i) {
    HS_CONTEXT("sample", i);
    const auto point = math::mobius_transform(source(i / 100.0f), warp);
    HS_EXPECT_LE(math::distance_between(point, end), MOTION);
  }
}

/** @brief A particle inside an event horizon dies on reaching the attractor,
 *         whatever its arrival distance. */
inline void test_mindsplatter_captured_particles_die() {
  using WB = MindSplatterWhiteBox;
  constexpr float STEP = Animation::MAX_ROTATION_STEP<288>;
  for (size_t preset = 0; preset < WB::MS::authored_preset_count(); ++preset) {
    HS_CONTEXT("preset", static_cast<int>(preset));
    reset_globals();
    WB::MS effect;
    effect.init();
    WB::select_preset(effect, preset);
    WB::step_state_without_render(effect);
    effect.advance_display();
    for (int phase = 0; phase < 64; ++phase) {
      HS_CONTEXT("phase", phase);
      const float distance = STEP * (2.0f + phase / 64.0f);
      HS_EXPECT_LE(WB::captured_lifetime(effect, distance), 8);
      effect.advance_display();
    }
  }
}

/** @brief Restoring a captured preset in a fresh effect preserves the base
 * mesh, emitter count and attractor count. */
inline void test_mindsplatter_whitebox_geometry_replay() {
  using MS = MindSplatter<SMALL_W, SMALL_H>;
  using WB = MindSplatterWhiteBox;
  constexpr size_t PRESET = 5;
  MS::BaseMesh mesh{};
  size_t emitters = 0, attractors = 0;

  const auto state = [&] {
    reset_globals();
    MS effect;
    effect.init();
    WB::select_preset(effect, PRESET);
    effect.setAnimationsPaused(true);
    WB::step_state_without_render(effect);
    mesh = WB::active_base_mesh(effect);
    emitters = WB::active_emitters(effect);
    attractors = WB::active_attractors(effect);
    HS_EXPECT_EQ(mesh, WB::preset_base_mesh(effect, PRESET));
    HS_EXPECT_GT(emitters, size_t{0});
    HS_EXPECT_GT(attractors, size_t{0});
    return WB::capture(effect);
  }();

  reset_globals();
  MS replay;
  replay.init();
  WB::restore(replay, state);
  HS_EXPECT_TRUE(WB::same_snapshot(state, WB::capture(replay)));
  HS_EXPECT_EQ(WB::active_base_mesh(replay), mesh);
  HS_EXPECT_EQ(WB::active_emitters(replay), emitters);
  HS_EXPECT_EQ(WB::active_attractors(replay), attractors);
}

/** @brief Frame count used to warm the saturated replay fixture. */
inline constexpr int SATURATED_WARMUP_FRAMES = 160;

/** @brief Captures a frozen particle pool after warming and filling its capacity. */
template <int W, int H> inline auto saturated_snapshot() {
  using WB = MindSplatterWhiteBox;
  reset_globals();
  pin_frame_clock(0);
  MindSplatter<W, H> effect;
  effect.init();
  for (int frame = 0; frame < SATURATED_WARMUP_FRAMES; ++frame) {
    hs_test::draw_pinned_frame(effect, frame);
  }
  WB::fill_particle_capacity(effect);
  auto snapshot = WB::capture(effect);
  HS_EXPECT_EQ(snapshot.particles.size(), WB::particle_capacity(effect));
  return snapshot;
}

/**
 * @brief Replays one frozen saturated state with exact particle and frame output.
 */
inline void test_mindsplatter_replay_snapshot_exact() {
  constexpr int W = SMALL_W;
  constexpr int H = SMALL_H;
  using MS = MindSplatter<W, H>;
  using WB = MindSplatterWhiteBox;
  using Snapshot = WB::ReplaySnapshot<W, H>;

  const Snapshot source = saturated_snapshot<W, H>();
  using Transition = typename Snapshot::Transition;
  Snapshot padded = source;
  constexpr size_t ACTIVE_END = offsetof(Transition, active) + sizeof(bool);
  constexpr size_t ELAPSED_BEGIN = offsetof(Transition, elapsed_frames);
  static_assert(ACTIVE_END < ELAPSED_BEGIN);
  for (size_t i = ACTIVE_END; i < ELAPSED_BEGIN; ++i)
    padded.transition[i] ^= 0xff;
  HS_EXPECT_TRUE(WB::same_snapshot(source, padded));
  auto changed_transition = std::bit_cast<Transition>(padded.transition);
  ++changed_transition.elapsed_frames;
  padded.transition = WB::object_bytes(changed_transition);
  HS_EXPECT_FALSE(WB::same_snapshot(source, padded));

  struct Replay {
    std::vector<Pixel> framebuffer;
    Snapshot post_step;
    bool restored_exactly = false;
  };
  auto replay = [&]() {
    reset_globals();
    hs_test::pin_frame_clock(SATURATED_WARMUP_FRAMES);
    Replay result;
    MS effect;
    effect.init();
    WB::restore(effect, source);
    result.restored_exactly = WB::same_snapshot(source, WB::capture(effect));

    WB::step_physics(effect);
    effect.advance_display();
    result.post_step = WB::capture(effect);
    WB::draw_particles(effect);
    effect.advance_display();
    capture_frame<W, H>(effect, result.framebuffer);
    return result;
  };

  const Replay first = replay();
  const Replay second = replay();
  hs::clear_mock_time();
  HS_EXPECT_TRUE(first.restored_exactly);
  HS_EXPECT_TRUE(second.restored_exactly);
  HS_EXPECT_TRUE(WB::same_snapshot(first.post_step, second.post_step));
  HS_EXPECT_EQ(first.framebuffer.size(), second.framebuffer.size());
  for (size_t i = 0; i < first.framebuffer.size(); ++i)
    HS_EXPECT_EQ(first.framebuffer[i], second.framebuffer[i]);
  HS_EXPECT_GT(count_lit(first.framebuffer), static_cast<size_t>(0));
}

/**
 * @brief The direct AA sink matches the AntiAlias pipeline in every quadrant
 * of a frozen particle pool filled to capacity.
 */
inline void test_mindsplatter_saturated_quadrant_sink_parity() {
  constexpr int W = SMALL_W;
  constexpr int H = SMALL_H;
  using MS = MindSplatter<W, H>;
  using WB = MindSplatterWhiteBox;
  using Snapshot = WB::ReplaySnapshot<W, H>;

  const Snapshot source = saturated_snapshot<W, H>();

  for (const ClipWindow &quadrant : quadrant_clips<W, H>()) {
    reset_globals();
    const ScopedTemporalSampling still(false);
    MS effect;
    effect.init();
    WB::restore(effect, source);
    effect.set_clip(quadrant.y0, quadrant.y1, quadrant.x0, quadrant.x1);

    WB::draw_particles_reference(effect);
    effect.advance_display();
    std::vector<Pixel> reference;
    capture_frame<W, H>(effect, reference);

    WB::draw_particles(effect);
    effect.advance_display();
    const Pixel *const direct = effect.display_buffer();

    FrameErrorStats diff;
    for (int y = quadrant.y0; y < quadrant.y1; ++y) {
      const size_t offset = static_cast<size_t>(y) * W + quadrant.x0;
      const size_t count = static_cast<size_t>(quadrant.x1 - quadrant.x0);
      diff = compare_buffers(
          std::span<const Pixel>(reference.data() + offset, count),
          std::span<const Pixel>(direct + offset, count), diff);
    }
    std::printf("sink parity quadrant x[%d,%d) y[%d,%d) lit=%zu changed=%zu "
                "coverage=%zu max_channel=%u total=%llu\n",
                quadrant.x0, quadrant.x1, quadrant.y0, quadrant.y1,
                diff.lit_reference_pixels, diff.different_pixels,
                diff.coverage_mismatches, diff.max_absolute_error,
                static_cast<unsigned long long>(diff.total_absolute_error));
    HS_EXPECT_GT(diff.lit_reference_pixels, static_cast<size_t>(0));
    HS_EXPECT_EQ(diff.different_pixels, static_cast<size_t>(0));
  }
}

/**
 * @brief Bounds the precomputed orientation matrix against quaternion rotation.
 */
inline void test_mindsplatter_rotation_matrix_equivalence() {
  using WB = MindSplatterWhiteBox;
  constexpr int W = DEFAULT_W;
  constexpr int H = DEFAULT_H;
  const math::MobiusParams TRANSFORMS[] = {
      math::MobiusParams(), math::MobiusParams(1, 0, -1.2f, 0, 0, 0, 1, 0),
      math::MobiusParams(1, 0, -0.6f, 0.6f, 0, 0, 1, 0),
      math::MobiusParams(0.7f, 0.2f, -0.4f, 0.9f, 0.3f, -0.6f, 1.1f, 0.5f)};
  const math::Quaternion ORIENTATIONS[] = {
      math::Quaternion(),
      math::make_rotation(math::X_AXIS, math::PI_F * 0.5f),
      math::make_rotation(math::Y_AXIS, math::PI_F),
      math::make_rotation(math::Z_AXIS, -math::PI_F * 0.75f),
      math::Quaternion(0.3f, -0.4f, 0.5f, -0.7f).normalized(),
      -math::Quaternion(0.2f, 0.8f, -0.3f, 0.45f).normalized()};

  struct Tap {
    int x, y;
    uint16_t alpha;
  };
  auto taps = [](const math::PixelCoords &p) {
    std::array<Tap, 4> result{};
    size_t count = 0;
    Filter::Screen::AntiAlias<W, H> aa;
    aa.plot(p.x, p.y, Pixel(), 0.0f, 1.0f,
            [&](float x, float y, const Pixel &, float, float alpha) {
              if (count < result.size())
                result[count] = {static_cast<int>(x), static_cast<int>(y),
                                 static_cast<uint16_t>(hs::clamp(
                                     alpha * 65535.0f + 0.5f, 0.0f, 65535.0f))};
              ++count;
            });
    HS_EXPECT_TRUE(count <= result.size());
    return std::pair{result, count};
  };

  float max_component_error = 0.0f;
  float max_angular_error = 0.0f;
  int coverage_differences = 0;
  int max_q16_error = 0;
  size_t sample_count = 0;

  auto check = [&](const math::Vector &v, const math::MobiusParams &transform,
                   const math::Quaternion &orientation) {
    const math::Vector reference =
        WB::reference_vertex(v, transform, orientation);
    const math::Vector matrix = WB::matrix_vertex(v, transform, orientation);
    max_component_error = hs_test::fold_worst(
        max_component_error,
        hs_test::fold_worst(
            std::abs(reference.x - matrix.x),
            hs_test::fold_worst(std::abs(reference.y - matrix.y),
                                std::abs(reference.z - matrix.z))));
    const float chord = (reference - matrix).length();
    max_angular_error = hs_test::fold_worst(
        max_angular_error, 2.0f * asinf(hs::clamp(chord * 0.5f, 0.0f, 1.0f)));

    const math::PixelCoords reference_pixel =
        math::vector_to_pixel<W, H>(reference);
    const math::PixelCoords matrix_pixel = math::vector_to_pixel<W, H>(matrix);
    const auto reference_taps = taps(reference_pixel);
    const auto matrix_taps = taps(matrix_pixel);
    bool same_coverage = reference_taps.second == matrix_taps.second;
    if (same_coverage) {
      for (size_t j = 0;
           j < std::min(reference_taps.second, reference_taps.first.size());
           ++j)
        same_coverage &= reference_taps.first[j].x == matrix_taps.first[j].x &&
                         reference_taps.first[j].y == matrix_taps.first[j].y;
    }
    if (!same_coverage) {
      ++coverage_differences;
    } else {
      for (size_t j = 0;
           j < std::min(reference_taps.second, reference_taps.first.size());
           ++j) {
        const int delta =
            std::abs(static_cast<int>(reference_taps.first[j].alpha) -
                     static_cast<int>(matrix_taps.first[j].alpha));
        max_q16_error = std::max(max_q16_error, delta);
      }
    }
    ++sample_count;
  };

  const math::Vector REPRESENTATIVE_VECTORS[] = {
      math::X_AXIS,
      math::Y_AXIS,
      math::Z_AXIS,
      -math::X_AXIS,
      -math::Y_AXIS,
      -math::Z_AXIS,
      math::Vector(1.0f, 1.0f, 1.0f).normalized(),
      math::Vector(-1.0f, 1.0f, -1.0f).normalized(),
  };
  hs::random().seed(0x6D617472);
  for (const math::MobiusParams &transform : TRANSFORMS) {
    for (const math::Quaternion &orientation : ORIENTATIONS) {
      for (const math::Vector &v : REPRESENTATIVE_VECTORS)
        check(v, transform, orientation);
      for (int i = 0; i < 20000; ++i) {
        const math::Vector v = rand_unit();
        check(v, transform, orientation);
      }
    }
  }

  std::printf("matrix samples=%zu component=%.9g angle=%.9g "
              "coverage=%d max_q16=%d\n",
              sample_count, max_component_error, max_angular_error,
              coverage_differences, max_q16_error);
  HS_EXPECT_LE(max_component_error, 5e-7f);
  HS_EXPECT_LE(max_angular_error, 5e-7f);
  HS_EXPECT_LE(static_cast<size_t>(coverage_differences), sample_count / 1000);
  // ULP-level drift between the two rotation formulas can flip an anti-alias
  // weight; the amount depends on host libm rounding.
  HS_EXPECT_LE(max_q16_error, 512);
}

/**
 * @brief Bounds rendered output drift from the matrix orientation path.
 */
inline void test_mindsplatter_rotation_matrix_framebuffer_error() {
  constexpr int W = SMALL_W;
  constexpr int H = SMALL_H;
  constexpr int FRAMES = 16;
  using MS = MindSplatter<W, H>;
  using WB = MindSplatterWhiteBox;
  const auto runs =
      render_toggled<W, H, FRAMES>(true, [](MS &effect, bool value) {
        WB::use_reference_orientation(effect, value);
      });
  const FrameRun &matrix = runs[0];
  const FrameRun &reference = runs[1];
  const FrameErrorStats diff = compare_buffers(reference.pixels, matrix.pixels);
  std::printf(
      "matrix framebuffer samples=%zu lit=%zu different=%zu coverage=%zu "
      "max_channel=%u total_channel=%llu\n",
      reference.pixels.size(), diff.lit_reference_pixels, diff.different_pixels,
      diff.coverage_mismatches, diff.max_absolute_error,
      static_cast<unsigned long long>(diff.total_absolute_error));
  HS_EXPECT_EQ(diff.coverage_mismatches, static_cast<size_t>(0));
  HS_EXPECT_GT(diff.lit_reference_pixels, static_cast<size_t>(0));
  HS_EXPECT_LE(diff.different_pixels, diff.lit_reference_pixels / 32);
  HS_EXPECT_LE(diff.max_absolute_error, 1u);
}

/** @brief Particle hue seeds are distinct and advance by a constant stride in
 *  emission order. */
inline void test_mindsplatter_particle_gradients_follow_emission_order() {
  using MS = MindSplatter<SMALL_W, SMALL_H>;
  using WB = MindSplatterWhiteBox;
  reset_globals();
  MS effect;
  effect.init();
  WB::step_physics(effect);
  const size_t count = WB::active_particles(effect);
  HS_EXPECT_EQ(count, WB::num_emitters(effect));
  HS_EXPECT_GT(count, size_t{1});
  if (count < 2)
    return;
  const uint16_t stride = static_cast<uint16_t>(
      WB::particle_color_seed(effect, 1) - WB::particle_color_seed(effect, 0));
  HS_EXPECT_NE(stride, 0);
  for (size_t i = 1; i < count; ++i) {
    const uint16_t seed = WB::particle_color_seed(effect, i);
    HS_EXPECT_EQ(
        static_cast<uint16_t>(seed - WB::particle_color_seed(effect, i - 1)),
        stride);
    for (size_t j = 0; j < i; ++j)
      HS_EXPECT_NE(seed, WB::particle_color_seed(effect, j));
  }
}

/**
 * @brief A manual preset outlasts the automatic blend it interrupts.
 * @details Manual selection cancels the active automatic blend; unpausing
 *          must not restore that blend's target.
 */
inline void test_mindsplatter_manual_preset_survives_unpause() {
  constexpr size_t MANUAL_PRESET = 5;
  using MS = MindSplatter<SMALL_W, SMALL_H>;
  constexpr int BLEND_FRAMES = MS::DEPARTURE.frames;
  using WB = MindSplatterWhiteBox;
  reset_globals();
  MS effect;
  effect.init();

  WB::advance_preset(effect);
  hs_test::run_frames(effect, 8);

  HS_EXPECT_TRUE(WB::transition_active(effect));
  HS_EXPECT_TRUE(effect.selectPreset(MANUAL_PRESET));
  HS_EXPECT_TRUE(effect.animations_paused());
  effect.setAnimationsPaused(false);
  hs_test::run_frames(effect, BLEND_FRAMES + 8);

  HS_EXPECT_EQ(effect.getPresetIndex(), MANUAL_PRESET);
  const auto &live = WB::live_params(effect);
  const auto &chosen = WB::preset_params(effect, MANUAL_PRESET);
  HS_EXPECT_EQ(live.base_mesh, chosen.base_mesh);
  HS_EXPECT_NEAR(live.friction, chosen.friction, 1e-6f);
  HS_EXPECT_NEAR(live.well_strength, chosen.well_strength, 1e-6f);
  HS_EXPECT_NEAR(live.initial_speed, chosen.initial_speed, 1e-6f);
  HS_EXPECT_NEAR(live.angular_speed, chosen.angular_speed, 1e-6f);
  HS_EXPECT_NEAR(live.warp_scale, chosen.warp_scale, 1e-6f);
}

/** @brief The show budget completes the final dwell after the extended startup hold. */
inline void test_mindsplatter_show_window_covers_final_dwell() {
  using MS = MindSplatter<SMALL_W, SMALL_H>;
  using WB = MindSplatterWhiteBox;
  reset_globals();
  MS effect;
  effect.init();
  bool visited_last = false;
  bool final_departure_armed = false;
  for (size_t frame = 0; frame < MS::cycle_frames(); ++frame) {
    pin_frame_clock(static_cast<int>(frame));
    WB::step_state_without_render(effect);
    effect.advance_display();
    const size_t index = effect.getPresetIndex();
    visited_last |= index + 1 == effect.getPresetCount();
    final_departure_armed |= visited_last && index == 0;
  }
  HS_EXPECT_TRUE(visited_last);
  HS_EXPECT_TRUE(final_departure_armed);
}

/** @brief A full timeline postpones transition and retries once per dwell. */
inline void test_mindsplatter_full_timeline_retries_transition() {
  using MS = MindSplatter<SMALL_W, SMALL_H>;
  using WB = MindSplatterWhiteBox;
  reset_globals();
  MS effect;
  effect.init();
  float sink = 0.0f;
  WB::saturate_timeline(effect, sink);
  const uint32_t dropped_before = Timeline::dropped_events();

  for (int f = 0; f < MS::INITIAL_DWELL_FRAMES; ++f)
    WB::tick_choreography(effect);
  HS_EXPECT_EQ(Timeline::dropped_events(), dropped_before + 1);
  HS_EXPECT_FALSE(WB::transition_active(effect));
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{0});

  // The rejection restarts the dwell, so the retry costs one drop per dwell
  // rather than one per frame.
  for (int f = 1; f < MS::PRESET_DWELL_FRAMES; ++f)
    WB::tick_choreography(effect);
  HS_EXPECT_EQ(Timeline::dropped_events(), dropped_before + 1);

  WB::tick_choreography(effect);
  HS_EXPECT_EQ(Timeline::dropped_events(), dropped_before + 2);
  HS_EXPECT_FALSE(WB::transition_active(effect));
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{0});

  WB::clear_timeline(effect);
  for (int f = 1; f < MS::PRESET_DWELL_FRAMES; ++f)
    WB::tick_choreography(effect);
  HS_EXPECT_FALSE(WB::transition_active(effect));
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{0});
  HS_EXPECT_EQ(Timeline::dropped_events(), dropped_before + 2);
  WB::tick_choreography(effect);
  HS_EXPECT_TRUE(WB::transition_active(effect));
  HS_EXPECT_EQ(effect.getPresetIndex(), size_t{1});
  HS_EXPECT_EQ(Timeline::dropped_events(), dropped_before + 2);
}

/** @brief Fusing the vertex pass into trail materialization is pixel exact. */
inline void test_mindsplatter_fused_vertex_framebuffer_parity() {
  constexpr int W = SMALL_W;
  constexpr int H = SMALL_H;
  constexpr int FRAMES = 16;
  using MS = MindSplatter<W, H>;
  using WB = MindSplatterWhiteBox;
  const auto runs =
      render_toggled<W, H, FRAMES>(true, [](MS &effect, bool value) {
        WB::use_reference_vertex_pass(effect, value);
      });
  const FrameErrorStats diff = compare_buffers(runs[1].pixels, runs[0].pixels);
  std::printf("fused vertex framebuffer samples=%zu lit=%zu different=%zu\n",
              runs[1].pixels.size(), diff.lit_reference_pixels,
              diff.different_pixels);
  HS_EXPECT_GT(diff.lit_reference_pixels, static_cast<size_t>(0));
  HS_EXPECT_EQ(diff.different_pixels, static_cast<size_t>(0));
}

/**
 * @brief The signed-axis hole kernel matches the all-attractor loop.
 */
inline void test_mindsplatter_hole_kernel_framebuffer_parity() {
  constexpr int W = SMALL_W;
  constexpr int H = SMALL_H;
  constexpr int FRAMES = 160;
  using MS = MindSplatter<W, H>;
  using WB = MindSplatterWhiteBox;
  const auto runs =
      render_toggled<W, H, FRAMES>(true, [](MS &effect, bool value) {
        WB::use_reference_hole_kernel(effect, value);
      });
  const FrameErrorStats diff = compare_buffers(runs[1].pixels, runs[0].pixels);
  std::printf("hole kernel framebuffer samples=%zu lit=%zu different=%zu "
              "coverage=%zu max_channel=%u total_channel=%llu\n",
              runs[1].pixels.size(), diff.lit_reference_pixels,
              diff.different_pixels, diff.coverage_mismatches,
              diff.max_absolute_error,
              static_cast<unsigned long long>(diff.total_absolute_error));
  HS_EXPECT_GT(diff.lit_reference_pixels, static_cast<size_t>(0));
  HS_EXPECT_EQ(diff.coverage_mismatches, static_cast<size_t>(0));
#if defined(HS_TEST_FAST_MATH)
  // Reassociation in the two shader paths can round a channel to adjacent
  // levels. Limit that drift to one pixel per ten thousand lit pixels.
  HS_EXPECT_LE(diff.max_absolute_error, 1u);
  HS_EXPECT_LE(diff.different_pixels, diff.lit_reference_pixels / 10000);
#else
  HS_EXPECT_EQ(diff.different_pixels, static_cast<size_t>(0));
#endif
}

/** @brief Clip clearing preserves every pixel displayed by the POV driver. */
inline void test_mindsplatter_clip_clear_display_parity() {
  using MS = MindSplatter<SMALL_W, SMALL_H>;
  std::vector<uint16_t> active;
  effects_tests::clip_clear_parity_one<MindSplatter>(
      "MindSplatter full lifetime", 160,
      [&](const MS &effect, int, int frame, bool full_clear) {
        const auto count = MindSplatterWhiteBox::active_particles(effect);
        if (full_clear) {
          if (frame == 0)
            active.clear();
          active.push_back(count);
        } else {
          HS_EXPECT_EQ(count, active[static_cast<size_t>(frame)]);
        }
      },
      true);
}

/**
 * @brief Bounds full-lifetime render drift from signed-axis physics.
 * @details Particle count and coverage stay exact; at each checkpoint at most
 * an eighth of lit pixels differ, by at most 1/32 of full scale.
 */
inline void test_mindsplatter_signed_axis_framebuffer_error() {
  constexpr int W = SMALL_W;
  constexpr int H = SMALL_H;
  constexpr int FRAMES = 160;
  using MS = MindSplatter<W, H>;
  using WB = MindSplatterWhiteBox;
  const auto runs =
      render_toggled<W, H, FRAMES>(false, [](MS &effect, bool value) {
        WB::use_reference_signed_axis_physics(effect, value);
      });
  const FrameRun &specialized = runs[0];
  const FrameRun &reference = runs[1];
  HS_EXPECT_EQ(reference.active.size(), specialized.active.size());
  for (size_t i = 0; i < reference.active.size(); ++i)
    HS_EXPECT_EQ(reference.active[i], specialized.active[i]);

  constexpr int CHECKPOINTS[] = {16, 80, FRAMES};
  for (const int frame : CHECKPOINTS) {
    const size_t offset = static_cast<size_t>(frame - 1) * W * H;
    const FrameErrorStats diff =
        compare_buffers(std::span(reference.pixels).subspan(offset, W * H),
                        std::span(specialized.pixels).subspan(offset, W * H));
    std::printf(
        "axis framebuffer frame=%d active=%u lit=%zu different=%zu coverage=%zu "
        "max_channel=%u total_channel=%llu\n",
        frame, reference.active[frame - 1], diff.lit_reference_pixels,
        diff.different_pixels, diff.coverage_mismatches,
        diff.max_absolute_error,
        static_cast<unsigned long long>(diff.total_absolute_error));
    HS_EXPECT_EQ(diff.coverage_mismatches, static_cast<size_t>(0));
    HS_EXPECT_GT(diff.lit_reference_pixels, static_cast<size_t>(0));
    HS_EXPECT_LE(diff.different_pixels, diff.lit_reference_pixels / 8);
    HS_EXPECT_LE(diff.max_absolute_error, uint32_t{UINT16_MAX} / 32);
  }
}

/**
 * @brief Pins the collapsed signed-axis hole kernel to the six-attractor loop.
 */
inline void test_mindsplatter_octahedral_hole_alpha_equivalence() {
  using WB = MindSplatterWhiteBox;
  constexpr float INV_SNORM16 = 1.0f / 32767.0f;
  auto check = [](const math::Vector &p) {
    HS_EXPECT_EQ(WB::hole_alpha(p), WB::reference_hole_alpha(p));
  };

  const math::Vector AXES[] = {math::X_AXIS,  -math::X_AXIS, math::Y_AXIS,
                               -math::Y_AXIS, math::Z_AXIS,  -math::Z_AXIS};
  for (const math::Vector &axis : AXES) {
    const math::Vector tangent = math::perpendicular_axis(axis);
    for (int i = 0; i <= 4096; ++i) {
      const float angle =
          (math::PI_F * 0.25f) * static_cast<float>(i) / 4096.0f;
      check(axis * cosf(angle) + tangent * sinf(angle));
    }
    const float horizon = WB::event_horizon();
    for (float angle :
         {std::nextafter(horizon, 0.0f), horizon,
          std::nextafter(horizon, std::numeric_limits<float>::infinity())})
      check(axis * cosf(angle) + tangent * sinf(angle));
  }

  hs::random().seed(0x0C7A);
  int outside_unit_sphere = 0;
  for (int i = 0; i < 100000; ++i) {
    math::Vector p = rand_unit();
    p = math::Vector(roundf(p.x * 32767.0f) * INV_SNORM16,
                     roundf(p.y * 32767.0f) * INV_SNORM16,
                     roundf(p.z * 32767.0f) * INV_SNORM16);
    if (math::dot(p, p) > 1.0f)
      ++outside_unit_sphere;
    check(p);
  }
  HS_EXPECT_GT(outside_unit_sphere, 1000);
}

/** @brief Attractor caps match independent quintic radial samples. */
inline void test_mindsplatter_attractor_hole_alpha_equivalence() {
  using MS = MindSplatter<SMALL_W, SMALL_H>;
  using WB = MindSplatterWhiteBox;
  reset_globals();

  MS effect;
  effect.init();
  constexpr MS::BaseMesh MESHES[] = {
      MS::BaseMesh::TETRAHEDRON, MS::BaseMesh::OCTAHEDRON,
      MS::BaseMesh::DODECAHEDRON, MS::BaseMesh::ICOSAHEDRON};
  for (MS::BaseMesh mesh : MESHES) {
    HS_EXPECT_EQ(effect.updateParameter("Base Mesh", static_cast<float>(mesh)),
                 ParamSetResult::APPLIED);
    effect.draw_frame();
    effect.advance_display();

    for (size_t i = 0; i < WB::active_attractors(effect); ++i) {
      const math::Vector attractor = WB::attractor_position(effect, i);
      const math::Vector tangent = math::perpendicular_axis(attractor);
      constexpr float FRACTIONS[] = {0.0f, 0.25f, 0.5f, 0.75f, 1.25f};
      constexpr float EXPECTED[] = {0.0f, 0.103515625f, 0.5f, 0.896484375f,
                                    1.0f};
      for (size_t sample = 0; sample < std::size(FRACTIONS); ++sample) {
        const float angle = WB::event_horizon() * FRACTIONS[sample];
        const math::Vector p = attractor * cosf(angle) + tangent * sinf(angle);
        HS_EXPECT_NEAR(WB::attractor_hole_alpha(effect, p), EXPECTED[sample],
                       1e-3f);
      }
    }
  }
}

/**
 * @brief Verifies every per-emitter emission phase stays wrapped to [0, 2pi)
 *        across frames at the max angular rate.
 * @details The range assertions only bind once the phase has passed 2pi, so
 *          the sweep runs at the Ang Spd slider top and counts the laps it
 *          observes.
 */
inline void test_mindsplatter_emit_phase_wrapped() {
  using WB = MindSplatterWhiteBox;
  reset_globals();
  WB::MS ms;
  ms.init();
  HS_EXPECT_EQ(ms.updateParameter("Ang Spd", 1.0f), ParamSetResult::APPLIED);

  std::vector<float> previous(WB::num_emitters(ms), 0.0f);
  int laps = 0;
  for (int f = 0; f < 64; ++f) {
    WB::step_state_without_render(ms);
    ms.advance_display();
    for (size_t i = 0; i < previous.size(); ++i) {
      const float ph = WB::emit_phase(ms, i);
      HS_EXPECT_GE(ph, 0.0f);
      HS_EXPECT_LT(ph, math::TWO_PI_F);
      if (ph < previous[i])
        ++laps;
      previous[i] = ph;
    }
  }
  HS_EXPECT_GT(laps, 0);
}

/** @brief Timed trails under a moving warp, orientation and head turn match
 *         frozen columns, event-horizon fade included: steady short edges as
 *         points, longer ones through the column walk. */
inline void test_mindsplatter_temporal_trail_oracle() {
  const ScopedTemporalSampling temporal_sampling(true);
  using WB = hs_test::effects_tests::MindSplatterWhiteBox;
  for (const float spacing : {1.0f, 6.0f}) {
    HS_CONTEXT("spacing", static_cast<int>(spacing));
    uint32_t setups = 0;
    WB::render_temporal_trails({.turn = 0.012f,
                                .shift = 0.03f,
                                .spacing = spacing,
                                .setups = &setups});
    if (spacing == 1.0f)
      HS_EXPECT_EQ(setups, 0u);
    else
      HS_EXPECT_GT(setups, 0u);
    const auto compare = [spacing](float turn, float shift, bool hole) {
      const auto render = [=](bool timed, float fraction, float displacement) {
        return WB::render_temporal_trails({.timed = timed,
                                           .fraction = fraction,
                                           .displacement = displacement,
                                           .turn = turn,
                                           .shift = shift,
                                           .spacing = spacing,
                                           .hole = hole});
      };
      return hs_test::seam_compare_render<288, 144>(render,
                                                    "MindSplatter trails")
          .energy;
    };
    float open_energy = 0.0f;
    for (const float turn : {0.0f, 0.012f, -0.012f})
      for (const float shift : {0.0f, 0.03f}) {
        if (turn == 0.0f && shift == 0.0f)
          continue;
        const float energy = compare(turn, shift, false);
        if (turn == 0.0f)
          open_energy = energy;
      }
    // The fade is anchored to unwarped positions while the warp moves the trail.
    HS_EXPECT_LT(compare(0.0f, 0.03f, true), 0.99f * open_energy);
  }
}

/**
 * @brief Module entry point for the MindSplatter white-box block.
 * @return Module result code from hs_test::end_module (0 on success).
 */
inline int run_mindsplatter_tests() {
  ModuleFixture fixture("mindsplatter");

  HS_RUN(test_mindsplatter_warp_interval);
  HS_RUN(test_mindsplatter_warp_episode_interval);
  HS_RUN(test_mindsplatter_skipped_draws_match);
  HS_RUN(test_mindsplatter_profile_selects_initialized_preset);
  HS_RUN(test_mindsplatter_base_mesh_selector);
  HS_RUN(test_mindsplatter_whitebox_geometry_replay);
  HS_RUN(test_mindsplatter_replay_snapshot_exact);
  HS_RUN(test_mindsplatter_captured_particles_die);
  HS_RUN(test_mindsplatter_captured_head_motion);
  HS_RUN(test_mindsplatter_saturated_quadrant_sink_parity);
  HS_RUN(test_mindsplatter_octahedral_hole_alpha_equivalence);
  HS_RUN(test_mindsplatter_attractor_hole_alpha_equivalence);
  HS_RUN(test_mindsplatter_rotation_matrix_equivalence);
  HS_RUN(test_mindsplatter_rotation_matrix_framebuffer_error);
  HS_RUN(test_mindsplatter_particle_gradients_follow_emission_order);
  HS_RUN(test_mindsplatter_fused_vertex_framebuffer_parity);
  HS_RUN(test_mindsplatter_hole_kernel_framebuffer_parity);
  HS_RUN(test_mindsplatter_clip_clear_display_parity);
  HS_RUN(test_mindsplatter_signed_axis_framebuffer_error);
  HS_RUN(test_mindsplatter_manual_preset_survives_unpause);
  HS_RUN(test_mindsplatter_full_timeline_retries_transition);
  HS_RUN(test_mindsplatter_show_window_covers_final_dwell);
  HS_RUN(test_mindsplatter_temporal_trail_oracle);
  HS_RUN(test_mindsplatter_emit_phase_wrapped);

  return fixture.result();
}

} // namespace mindsplatter_tests
} // namespace hs_test
