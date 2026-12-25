/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "effects/MeshFeedback.h"
#include "tests/effects/fixture.h"

namespace hs_test::effects_tests {

// ---------------------------------------------------------------------------
// MeshFeedback: draw ordering, base-mesh selection, export arity and storage
// ---------------------------------------------------------------------------

/** @brief Compares the preset-controlled feedback fields.
 * @param a First style.
 * @param b Second style.
 * @return True when their preset fields agree. */
inline bool same_preset_style(const Feedback::Style &a,
                              const Feedback::Style &b) {
  return a.fade == b.fade && a.hue_shift == b.hue_shift && a.scale == b.scale &&
         a.amplitude == b.amplitude && a.frequency == b.frequency &&
         a.speed == b.speed && a.space_fn == b.space_fn &&
         a.color_fn == b.color_fn;
}

/** @brief White-box accessor for MeshFeedback's style / noise / preset state. */
struct MeshFeedbackWhiteBox {
  using MF = MeshFeedback<SMALL_W, SMALL_H>;

  /** @brief Renders the production source mesh or a frozen orientation.
   * @param timed Uses the production temporal mesh draw.
   * @param fraction Frozen frame fraction.
   * @param displacement Vertical frozen-reference offset in pixels.
   * @param motion Frame rotation angle in radians.
   * @param pixels Optional exact RGB framebuffer output.
   * @param still_route Uses the still mesh route for a frozen reference.
   * @return Row-major normalized mean RGB channels. */
  static std::vector<float> render_temporal_source(
      bool timed, float fraction, float displacement, float motion = 0.012f,
      std::vector<Pixel> *pixels = nullptr, bool still_route = false) {
    reset_globals();
    MeshFeedback<DEFAULT_W, DEFAULT_H> fx;
    fx.init();
    const math::Vector axis = math::Vector(0.2f, 1.0f, 0.1f).normalized();
    const auto start_pose = math::make_rotation(math::X_AXIS, 0.27f);
    fx.orientation.set(start_pose);
    fx.orientation.push(math::make_rotation(axis, motion) * start_pose);
    {
      Canvas canvas(fx);
      auto shader = [&](const math::Vector &, Fragment &f) {
        f.color = fx.mesh_shade;
      };
      Pipeline<DEFAULT_W, DEFAULT_H, Filter::World::Orient,
               Filter::Screen::AntiAlias<DEFAULT_W, DEFAULT_H>>
          pipeline(Filter::World::Orient(fx.orientation),
                   Filter::Screen::AntiAlias<DEFAULT_W, DEFAULT_H>{});
      pipeline.init_storage(persistent_arena);
      if (!timed) {
        const auto pose = fx.orientation.sample(fraction);
        fx.orientation.set(pose);
        if (displacement != 0.0f) {
          for (auto &v : fx.mesh.vertices) {
            const auto world = math::rotate(v, pose);
            v = math::rotate(hs_test::displace_reference_rows<DEFAULT_H>(
                                 world, displacement),
                             pose.conjugate());
          }
        }
      }
      if (!timed && still_route)
        Plot::Mesh::draw<DEFAULT_W, DEFAULT_H>(
            pipeline, canvas, fx.mesh, fx.edges, FragmentShaderRef(shader));
      else
        Plot::Mesh::draw_timed<DEFAULT_W, DEFAULT_H>(
            pipeline, canvas, fx.mesh, fx.edges, shader, MF::MESH_GEOMETRY);
    }
    fx.advance_display();
    if (pixels)
      capture_frame<DEFAULT_W, DEFAULT_H>(fx, *pixels);
    return capture_mean_channel<DEFAULT_W, DEFAULT_H>(fx);
  }

  static const Feedback::Style &style(const MF &fx) { return fx.params.style; }
  static MF::BaseMesh base_mesh(const MF &fx) { return fx.params.base_mesh; }
  static MF::BaseMesh active_base_mesh(const MF &fx) {
    return fx.active_base_mesh;
  }
  static size_t mesh_vertices(const MF &fx) { return fx.mesh.vertices.size(); }
  static size_t mesh_edges(const MF &fx) { return fx.edges.size(); }
  static const Animation::NoiseParams &noise(const MF &fx) {
    return fx.noise_params;
  }
  static size_t preset_index(const MF &fx) { return fx.getPresetIndex(); }
  static size_t mesh_storage_mark(const MF &fx) { return fx.mesh_storage_mark; }
  static void rebuild_mesh(MF &fx, MF::BaseMesh base_mesh) {
    fx.rebuild_mesh(base_mesh);
  }
  /** @brief True when @p target lies inside the effect's Params storage. */
  static bool in_params(const MF &fx, const void *target) {
    const auto *begin = reinterpret_cast<const unsigned char *>(&fx.params);
    const auto *at = static_cast<const unsigned char *>(target);
    return at >= begin && at < begin + sizeof(fx.params);
  }
};

/**
 * @brief Renders MeshFeedback for `frames` frames and copies out the last frame.
 * @param out Receives the displayed frame, SMALL_W * SMALL_H pixels row-major.
 * @param frames Number of frames to render.
 * @param feedback Value written to the Feedback toggle before the first frame.
 */
inline void meshfeedback_capture(std::vector<Pixel> &out, int frames,
                                 bool feedback) {
  render_capture<MeshFeedback, SMALL_W, SMALL_H>(
      out, frames, nullptr, nullptr, [feedback](MeshFeedbackWhiteBox::MF &fx) {
        HS_EXPECT_EQ(fx.updateParameter("Feedback", feedback ? 1.0f : 0.0f),
                     ParamSetResult::APPLIED);
      });
  hs::clear_mock_time();
}

/**
 * @brief Verifies the feedback flush never decays the same frame's wireframe.
 * @details The flush overwrites the draw buffer with the warped previous
 *          frame. With the flush leading, every channel of a feedback-on render
 *          is at least the feedback-off render's, and strictly greater somewhere.
 */
inline void test_meshfeedback_flush_precedes_mesh_draw() {
  // Well past the empty-history early-out, short of the preset rotation.
  constexpr int FRAMES = 48;
  std::vector<Pixel> lit, bare;
  meshfeedback_capture(lit, FRAMES, true);
  meshfeedback_capture(bare, FRAMES, false);

  int decayed = 0, accumulated = 0;
  const uint64_t bare_energy = frame_energy(bare);
  for (size_t i = 0; i < lit.size(); ++i) {
    const Pixel &a = lit[i], &b = bare[i];
    if (a.r < b.r || a.g < b.g || a.b < b.b)
      ++decayed;
    if (a.r > b.r || a.g > b.g || a.b > b.b)
      ++accumulated;
  }

  std::printf("  MeshFeedback flush order: decayed=%d accumulated=%d "
              "wireframe energy=%llu\n",
              decayed, accumulated,
              static_cast<unsigned long long>(bare_energy));
  // A pair of black frames would agree trivially.
  HS_EXPECT_GT(bare_energy, 0u);
  HS_EXPECT_EQ(decayed, 0);
  HS_EXPECT_GT(accumulated, 0);
}

/**
 * @brief Drives the preset rotation and pins the switch-frame noise sync.
 * @details Crosses two dwell boundaries. The bound NoiseParams must already
 *          carry the incoming preset's scalars when the switch frame ends.
 */
inline void test_meshfeedback_preset_rotation_syncs_noise() {
  using WB = MeshFeedbackWhiteBox;
  using MF = WB::MF;
  reset_globals();
  pin_frame_clock(0);

  MF fx;
  fx.init();
  HS_EXPECT_EQ(WB::preset_index(fx), 0u);

  const auto in_sync = [&fx]() {
    const Feedback::Style &s = WB::style(fx);
    const Animation::NoiseParams &n = WB::noise(fx);
    return n.amplitude == s.amplitude && n.frequency == s.frequency &&
           n.speed == s.speed && n.scale == s.scale;
  };
  const auto matches_preset = [&fx](size_t idx) {
    const Feedback::Style &s = WB::style(fx);
    const Feedback::Style &p = MF::PRESETS[idx].params.style;
    return same_preset_style(s, p);
  };

  int switches = 0, desynced = 0, wrong_preset = 0;
  size_t previous_index = WB::preset_index(fx);
  for (int f = 1; f <= 2 * MF::PRESET_DWELL_FRAMES + 1; ++f) {
    draw_pinned_frame(fx, f);

    const size_t expect_idx =
        static_cast<size_t>(f / MF::PRESET_DWELL_FRAMES) % MF::PRESETS.size();
    if (WB::preset_index(fx) != expect_idx)
      ++wrong_preset;
    if (WB::preset_index(fx) != previous_index) {
      ++switches;
      previous_index = WB::preset_index(fx);
    }
    if (f % MF::PRESET_DWELL_FRAMES == 0) {
      // The live style is the incoming preset, and the noise the flush reads
      // already followed it within this same frame.
      HS_EXPECT_TRUE(matches_preset(expect_idx));
      HS_EXPECT_TRUE(in_sync());
    }
    if (!in_sync())
      ++desynced;
  }
  hs::clear_mock_time();

  std::printf("  MeshFeedback presets: %d switches, %d desynced frames, "
              "%d wrong index\n",
              switches, desynced, wrong_preset);
  HS_EXPECT_EQ(switches, 2);
  HS_EXPECT_EQ(wrong_preset, 0);
  HS_EXPECT_EQ(desynced, 0);
}

/** @brief Verifies MeshFeedback presets and GUI carry the selected solid. */
inline void test_meshfeedback_base_mesh_selector() {
  using WB = MeshFeedbackWhiteBox;
  using MF = WB::MF;
  reset_globals();

  MF effect;
  effect.init();

  HS_REQUIRED_PARAM(base_mesh, effect, "Base Mesh");

  HS_EXPECT_EQ(base_mesh->option_count,
               static_cast<int>(Solids::BASE_MESH_COUNT));
  HS_EXPECT_TRUE(base_mesh->animated);
  for (size_t i = 0; i < MF::PRESETS.size(); ++i) {
    HS_CONTEXT("preset", i);
    HS_EXPECT_LT(static_cast<size_t>(MF::PRESETS[i].params.base_mesh),
                 Solids::BASE_MESH_COUNT);
    HS_EXPECT_TRUE(effect.selectPreset(i));
    effect.draw_frame();
    effect.advance_display();
    HS_EXPECT_EQ(WB::active_base_mesh(effect), MF::PRESETS[i].params.base_mesh);
  }

  const auto selected = static_cast<MF::BaseMesh>(
      (static_cast<size_t>(WB::active_base_mesh(effect)) + 1) %
      Solids::BASE_MESH_COUNT);
  HS_EXPECT_NE(WB::active_base_mesh(effect), selected);
  HS_EXPECT_EQ(
      effect.updateParameter("Base Mesh", static_cast<float>(selected)),
      ParamSetResult::APPLIED);
  effect.draw_frame();
  effect.advance_display();
  HS_EXPECT_EQ(WB::base_mesh(effect), selected);
  HS_EXPECT_EQ(WB::active_base_mesh(effect), selected);
  HS_EXPECT_GT(WB::mesh_vertices(effect), 0u);
  HS_EXPECT_GT(WB::mesh_edges(effect), 0u);
}

/**
 * @brief Verifies MeshFeedback's preset export covers its Params in member
 *   order.
 * @details A preset export emits one value per preset-flagged param, in
 *   registration order, into a PresetEntry<Params> aggregate. A param backed by
 *   a member outside Params must be marked global.
 */
inline void test_meshfeedback_preset_export_arity() {
  using WB = MeshFeedbackWhiteBox;
  using MF = WB::MF;
  reset_globals();

  MF effect;
  effect.init();

  int preset_params = 0;
  const void *previous = nullptr;
  for (const auto &def : effect.getParameters()) {
    HS_CONTEXT(def.name);
    HS_EXPECT_EQ(def.preset, WB::in_params(effect, def.target));
    if (!def.preset)
      continue;
    HS_EXPECT_TRUE(std::less<const void *>{}(previous, def.target));
    previous = def.target;
    ++preset_params;
  }
  HS_EXPECT_GT(preset_params, 0);
}

/** @brief Verifies repeated MeshFeedback mesh changes reuse arena storage. */
inline void test_meshfeedback_mesh_rebuild_reuses_storage() {
  using WB = MeshFeedbackWhiteBox;
  using MF = WB::MF;
  reset_globals();

  MF effect;
  effect.init();

  const size_t storage_mark = WB::mesh_storage_mark(effect);
  std::array<size_t, Solids::BASE_MESH_COUNT> first_cycle_offsets{};
  for (size_t i = 0; i < Solids::BASE_MESH_COUNT; ++i) {
    WB::rebuild_mesh(effect, static_cast<MF::BaseMesh>(i));
    first_cycle_offsets[i] = persistent_arena.get_offset();
    HS_EXPECT_GT(first_cycle_offsets[i], storage_mark);
  }

  for (size_t i = 0; i < Solids::BASE_MESH_COUNT; ++i) {
    WB::rebuild_mesh(effect, static_cast<MF::BaseMesh>(i));
    HS_EXPECT_EQ(persistent_arena.get_offset(), first_cycle_offsets[i]);
  }
}

/** @brief Production MeshFeedback source matches the per-column frozen mesh. */
inline void test_meshfeedback_temporal_source_oracle() {
  const ScopedTemporalSampling temporal_sampling(true);
  auto render = [](bool timed, float fraction, float displacement) {
    return MeshFeedbackWhiteBox::render_temporal_source(timed, fraction,
                                                        displacement);
  };
  hs_test::seam_compare_render<DEFAULT_W, DEFAULT_H>(render,
                                                     "MeshFeedback source");
}

/** @brief A still orientation draws the source through the column walk as
 * its frozen frame does, lighting the still route's footprint. */
inline void test_meshfeedback_stationary_timed_source() {
  std::vector<Pixel> timed, frozen, still;
  Spacetime::geometry_counters = {};
  MeshFeedbackWhiteBox::render_temporal_source(true, 1.0f, 0.0f, 0.0f, &timed);
  HS_EXPECT_GT(Spacetime::geometry_counters.column_draw_setups, 0u);
  MeshFeedbackWhiteBox::render_temporal_source(false, 1.0f, 0.0f, 0.0f,
                                               &frozen);
  MeshFeedbackWhiteBox::render_temporal_source(false, 1.0f, 0.0f, 0.0f, &still,
                                               true);
  size_t differences = 0, lit = 0, still_lit = 0;
  for (size_t i = 0; i < timed.size(); ++i) {
    differences += timed[i].r != frozen[i].r || timed[i].g != frozen[i].g ||
                   timed[i].b != frozen[i].b;
    lit += timed[i].r > 0;
    still_lit += still[i].r > 0;
  }
  HS_EXPECT_EQ(differences, size_t{0});
  HS_EXPECT_GT(lit * 100, still_lit * 97);
  HS_EXPECT_LT(lit * 100, still_lit * 103);
}

/** @brief Seam step ratios of MeshFeedback's rows, by row band. */
struct MeshFeedbackCutSteps {
  double middle;    ///< Arm cuts, rows outside the pole caps.
  double cap;       ///< Arm cuts, pole-cap rows away from the poles.
  double infill;    ///< Arm cuts, pole-cap rows next to the poles.
  double latitude;  ///< Steps between adjacent pole-cap rows.
  int latitude_row; ///< Row of the largest latitude step.
};

/**
 * @brief Runs one MeshFeedback preset and scores its seams.
 * @param preset Preset index.
 * @param seed Random seed, or zero for the default.
 * @return Per band, the larger of the two cuts' ratio of the mean colour step
 *         from an arm's last column to the next frame's first over the mean
 *         step between adjacent columns beside the cut; and over the pole-cap
 *         rows, the largest ratio of a row's mean colour step to the row above
 *         over the steps of the two rows on each side.
 */
inline MeshFeedbackCutSteps meshfeedback_cut_steps(size_t preset,
                                                   uint32_t seed) {
  constexpr int W = DEFAULT_W, H = DEFAULT_H;
  constexpr int WARM_FRAMES = 60, FRAMES = 150, BESIDE = 3;
  // Rows whose step to the row above is scored: the pole caps short of the
  // pole rows and their neighbours' reach.
  constexpr int CAP_ROWS = 26, EDGE = 3;
  constexpr int INFILL_ROWS = ::Feedback::Style{}.downsample;
  reset_globals();
  if (seed)
    hs::random().seed(seed);
  pin_frame_clock(0);
  MeshFeedback<W, H> fx;
  fx.init();
  HS_EXPECT_TRUE(fx.selectPreset(preset));
  enum Band { MIDDLE, CAP, INFILL };
  std::vector<double> steps[3];
  for (auto &band : steps)
    band.assign(W, 0.0);
  std::vector<double> row_steps(H, 0.0);
  std::vector<Pixel> previous(W * H), current(W * H);
  for (int f = 0; f <= WARM_FRAMES + FRAMES; ++f) {
    draw_pinned_frame(fx, f);
    capture_frame<W, H>(fx, current);
    if (f > WARM_FRAMES)
      for (int y = 1; y < H - 1; ++y) {
        const bool polar =
            hs::SphericalFieldLayout<W, H>::latitude_sine(y) < 0.5f;
        const Band band = !polar                                    ? MIDDLE
                          : y >= INFILL_ROWS && y < H - INFILL_ROWS ? CAP
                                                                    : INFILL;
        for (int x = 0; x < W; ++x) {
          const Pixel a = current[y * W + x];
          const Pixel b = x % (W / 2) == 0 ? previous[y * W + (x + W - 1) % W]
                                           : current[y * W + x - 1];
          steps[band][x] += channel_gap_sum(a, b);
          row_steps[y] += channel_gap_sum(a, current[(y - 1) * W + x]);
        }
      }
    std::swap(previous, current);
  }
  auto ratio = [&](const std::vector<double> &step) {
    double worst = 0.0;
    for (int cut : {0, W / 2}) {
      double beside = 0.0;
      for (int k = 1; k <= BESIDE; ++k)
        beside += step[(cut + k) % W] + step[(cut + W - k) % W];
      HS_EXPECT_GT(beside, 0.0);
      worst = std::max(worst, step[cut] * 2 * BESIDE / beside);
    }
    return worst;
  };
  double latitude = 0.0;
  int latitude_row = 0;
  for (int y = EDGE; y < H - EDGE; ++y) {
    if (y > CAP_ROWS && y < H - CAP_ROWS)
      continue;
    const double beside = (row_steps[y - 2] + row_steps[y - 1] +
                           row_steps[y + 1] + row_steps[y + 2]) /
                          4.0;
    HS_EXPECT_GT(beside, 0.0);
    const double step = row_steps[y] / beside;
    if (step > latitude) {
      latitude = step;
      latitude_row = y;
    }
  }
  return {ratio(steps[MIDDLE]), ratio(steps[CAP]), ratio(steps[INFILL]),
          latitude, latitude_row};
}

/** @brief Prints one preset's seam scores. */
inline void print_meshfeedback_cut_steps(size_t preset, uint32_t seed,
                                         const MeshFeedbackCutSteps &steps) {
  std::printf("  MeshFeedback preset %zu seed %u cut steps: middle=%.3f "
              "cap=%.3f infill=%.3f latitude=%.3f (row %d)\n",
              preset, seed, steps.middle, steps.cap, steps.infill,
              steps.latitude, steps.latitude_row);
}

/** @brief Largest arm-cut step ratio allowed on the rows outside the caps. */
constexpr double MESHFEEDBACK_MIDDLE_CUT_BOUND = 1.15;
/** @brief Largest arm-cut step ratio allowed on the cap rows. */
constexpr double MESHFEEDBACK_CAP_CUT_BOUND = 1.2;
/** @brief Largest arm-cut step ratio allowed on the infill rows, whose
 *  longitude filter leaves each arm's edge columns unfiltered. */
constexpr double MESHFEEDBACK_INFILL_CUT_BOUND = 1.55;
/** @brief Largest latitude step ratio allowed across the pole caps. */
constexpr double MESHFEEDBACK_LATITUDE_BOUND = 1.28;

/** @brief Tight/wiggling wormhole cap seam bound. */
constexpr double MESHFEEDBACK_WORMHOLE_CAP_BOUND = 1.1;
/** @brief Tight/wiggling wormhole infill seam bound. */
constexpr double MESHFEEDBACK_WORMHOLE_INFILL_BOUND = 1.2;
/** @brief Tight/wiggling wormhole latitude seam bound. */
constexpr double MESHFEEDBACK_WORMHOLE_LATITUDE_BOUND = 1.2;

/**
 * @brief Every MeshFeedback preset steps across the arm cuts, and between
 *        adjacent pole-cap rows, about as far as between the pixels beside
 *        them.
 */
inline void test_meshfeedback_all_presets_arm_cut_steps() {
  const ScopedTemporalSampling column_basis(true);
  MeshFeedbackCutSteps worst{};
  int wormhole_runs = 0;
  for (size_t preset = 0; preset < MeshFeedbackWhiteBox::MF::PRESET_COUNT;
       ++preset)
    for (uint32_t seed : {0u, 11u}) {
      const MeshFeedbackCutSteps steps = meshfeedback_cut_steps(preset, seed);
      print_meshfeedback_cut_steps(preset, seed, steps);
      const auto matches_style = [&](const Feedback::Style &expected) {
        const auto &style =
            MeshFeedbackWhiteBox::MF::PRESETS[preset].params.style;
        return same_preset_style(style, expected);
      };
      if (matches_style(Feedback::Style::TightWormhole()) ||
          matches_style(Feedback::Style::WigglingWormhole())) {
        ++wormhole_runs;
        HS_CONTEXT("preset", preset);
        HS_EXPECT_LT(steps.cap, MESHFEEDBACK_WORMHOLE_CAP_BOUND);
        HS_EXPECT_LT(steps.infill, MESHFEEDBACK_WORMHOLE_INFILL_BOUND);
        HS_EXPECT_LT(steps.latitude, MESHFEEDBACK_WORMHOLE_LATITUDE_BOUND);
      }
      worst.middle = std::max(worst.middle, steps.middle);
      worst.cap = std::max(worst.cap, steps.cap);
      worst.infill = std::max(worst.infill, steps.infill);
      worst.latitude = std::max(worst.latitude, steps.latitude);
    }
  std::printf("  MeshFeedback worst cut steps: middle=%.3f cap=%.3f "
              "infill=%.3f latitude=%.3f\n",
              worst.middle, worst.cap, worst.infill, worst.latitude);
  HS_EXPECT_GT(wormhole_runs, 0);
  HS_EXPECT_LT(worst.middle, MESHFEEDBACK_MIDDLE_CUT_BOUND);
  HS_EXPECT_LT(worst.cap, MESHFEEDBACK_CAP_CUT_BOUND);
  HS_EXPECT_LT(worst.infill, MESHFEEDBACK_INFILL_CUT_BOUND);
  HS_EXPECT_LT(worst.latitude, MESHFEEDBACK_LATITUDE_BOUND);
}

} // namespace hs_test::effects_tests
