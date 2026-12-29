/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief ForkFest effect tests.
 */

#include <algorithm>
#include <array>
#include <cstdio>
#include <memory>
#include <string_view>
#include <vector>

#include "effects/ForkFest.h"
#include "tests/branch_configs.h"
#include "tests/effects/fixture.h"

namespace hs_test::effects_tests {

/** @brief Only Width and Taper belong to the Scan strokes group. */
inline void test_fork_fest_parameter_groups() {
  ForkFest<SMALL_W, SMALL_H> fx;
  fx.init();
  for (const auto &param : fx.getParameters()) {
    const std::string_view name = param.name;
    const bool scan = name == "Width" || name == "Taper";
    HS_EXPECT_TRUE(param.group != nullptr);
    if (param.group)
      HS_EXPECT_EQ(std::string_view(param.group->title),
                   scan ? "Scan strokes" : "General");
  }
}

/** @brief ForkFest renders lit frames on both flat and temporal surfaces. */
inline void test_fork_fest_renders_lit_frames() {
  for (bool flat : {false, true}) {
    reset_globals();
    const ScopedTemporalSampling sampling(!flat);
    pin_frame_clock(0);
    ForkFest<SMALL_W, SMALL_H> fx;
    fx.init();
    uint64_t total_energy = 0;
    for (int f = 0; f < 16; ++f) {
      draw_pinned_frame(fx, f);
      total_energy += frame_energy<SMALL_W, SMALL_H>(fx);
    }
    HS_EXPECT_GT(total_energy, uint64_t{0});
    hs::clear_mock_time();
  }
}

/** @brief Color modes render distinctly and switching to Burst starts a full wave. */
inline void test_fork_fest_param_edits_and_color_modes() {
  using Mode = Animation::BranchColorMode;
  const ScopedTemporalSampling sampling(true);
  std::array<std::vector<Pixel>, 4> frames;
  for (const auto mode : {Mode::DEPTH, Mode::AGE, Mode::NOISE, Mode::LINEAGE}) {
    HS_CONTEXT("color mode", static_cast<int>(mode));
    reset_globals();
    pin_frame_clock(0);
    ForkFest<SMALL_W, SMALL_H> fx;
    fx.init();
    HS_EXPECT_EQ(fx.updateParameter("Color Mode", static_cast<float>(mode)),
                 ParamSetResult::APPLIED);
    for (int f = 0; f < 10; ++f)
      draw_pinned_frame(fx, f);
    auto &pixels = frames[static_cast<size_t>(mode)];
    capture_frame<SMALL_W, SMALL_H>(fx, pixels);
    HS_EXPECT_GT(frame_energy(pixels), uint64_t{0});

    if (mode == Mode::LINEAGE) {
      const auto before = fx.branching_stats().live_blocks;
      HS_EXPECT_EQ(fx.updateParameter(
                       "Growth Mode",
                       static_cast<float>(Animation::BranchGrowthMode::BURST)),
                   ParamSetResult::APPLIED);
      draw_pinned_frame(fx, 10);
      HS_EXPECT_GE(fx.branching_stats().live_blocks,
                   before + fx.workbench_params().seeds);
      HS_EXPECT_GT((frame_energy<SMALL_W, SMALL_H>(fx)), uint64_t{0});
    }
  }
  for (size_t i = 0; i < frames.size(); ++i)
    for (size_t j = i + 1; j < frames.size(); ++j) {
      HS_CONTEXT("modes", i, j);
      HS_EXPECT_TRUE(frames[i] != frames[j]);
    }
  hs::clear_mock_time();
}

/** @brief Generation-zero Scan strokes share a depth color but vary by lineage. */
inline void test_fork_fest_scan_depth_color() {
  using Mode = Animation::BranchColorMode;
  for (const auto mode : {Mode::DEPTH, Mode::LINEAGE}) {
    HS_CONTEXT("color mode", static_cast<int>(mode));
    reset_globals();
    const ScopedTemporalSampling sampling(true);
    pin_frame_clock(0);
    ForkFest<SMALL_W, SMALL_H> fx;
    fx.init();
    Animation::BranchingParams record;
    record.seeds = 8;
    record.max_depth = 1;
    record.fork_depth = 0;
    record.color_mode = mode;
    record.palette = Animation::BranchPalette::EMBER;
    record.stroke = Animation::BranchStroke::SCAN;
    HS_EXPECT_TRUE(fx.apply_workbench_params(record, true));
    fx.setAnimationsPaused(true);
    for (int f = 0; f < 8; ++f)
      draw_pinned_frame(fx, f);
    std::vector<Pixel> pixels;
    capture_frame<SMALL_W, SMALL_H>(fx, pixels);
    const auto peak = std::ranges::max(pixels, {}, pixel_energy);
    const auto energy = pixel_energy(peak);
    HS_EXPECT_GT(energy, 0u);
    if (!energy)
      continue;
    uint16_t worst = 0;
    for (const Pixel p : pixels) {
      const float scale = static_cast<float>(pixel_energy(p)) / energy;
      if (scale >= 0.25f)
        worst = std::max(worst, max_channel_gap(p, peak * scale));
    }
    if (mode == Mode::DEPTH)
      HS_EXPECT_LE(worst, 4);
    else
      HS_EXPECT_GT(worst, 4);
  }
  hs::clear_mock_time();
}

/** @brief Every authored ForkFest preset produces lit output. */
inline void test_fork_fest_all_presets_render_lit() {
  using FX = ForkFest<SMALL_W, SMALL_H>;
  for (size_t idx = 0; idx < FX::PRESETS.size(); ++idx) {
    HS_CONTEXT("preset", idx);
    reset_globals();
    const ScopedTemporalSampling sampling(true);
    pin_frame_clock(0);
    FX fx;
    HS_EXPECT_TRUE(fx.restore_parameters(
        {FX::PARAMETER_SCHEMA_VERSION, FX::PRESETS[idx].params}));
    fx.init();
    fx.setAnimationsPaused(true);
    uint64_t energy = 0;
    for (int f = 0; f < 24; ++f) {
      draw_pinned_frame(fx, f);
      energy += frame_energy<SMALL_W, SMALL_H>(fx);
    }
    HS_EXPECT_GT(energy, uint64_t{0});
  }
  hs::clear_mock_time();
}

/** @brief Device capacities avoid drops across presets, sizing loads and a burst switch. */
inline void test_fork_fest_capacities_zero_drops() {
  using DeviceForkFest = ForkFest<288, 144>;
  using DeviceForest = typename DeviceForkFest::Forest;

  std::vector<uint8_t> backing(DeviceForkFest::FOREST_ALLOC_BYTES + 256u);
  Arena arena(backing.data(), backing.size());
  auto sim = std::make_unique<DeviceForest>();
  sim->init(arena, DeviceForkFest::SIM_FPS);

  for (size_t idx = 0; idx < DeviceForkFest::PRESETS.size(); ++idx) {
    HS_CONTEXT(DeviceForkFest::PRESET_IDS[idx].data());
    for (const auto stroke :
         {Animation::BranchStroke::PLOT, Animation::BranchStroke::SCAN}) {
      HS_CONTEXT("stroke", static_cast<int>(stroke));
      for (const uint32_t seed : {1337u, 11310u}) {
        HS_CONTEXT("seed", seed);
        Animation::BranchingParams params = DeviceForkFest::PRESETS[idx].params;
        params.stroke = stroke;
        params.seed = seed;
        sim->regrow(params);
        for (int f = 0; f < 960; ++f)
          sim->advance(1.0f);
        const auto &st = sim->stats();
        HS_EXPECT_EQ(st.dropped_spawns, 0u);
        HS_EXPECT_EQ(st.dropped_forks, 0u);
        HS_EXPECT_EQ(st.dropped_events, 0u);
      }
    }
  }

  // Sizing loads cover Relay in PLOT and Lichtenberg in SCAN.
  for (int pass = 0; pass < 2; ++pass) {
    const bool test_scan = (pass == 1);
    Animation::BranchingParams load = test_scan
                                          ? branch_configs::LICHTENBERG_PARAMS
                                          : branch_configs::RELAY_PARAMS;
    load.seeds = test_scan ? 8u : 16u;
    load.stroke = test_scan ? Animation::BranchStroke::SCAN
                            : Animation::BranchStroke::PLOT;
    sim->regrow(load);
    uint32_t peak_live_bytes = 0u, peak_blocks = 0u, peak_runs = 0u;
    uint32_t peak_nodes = 0u, peak_tips = 0u;
    for (int f = 0; f < 960; ++f) {
      sim->advance(1.0f);
      const auto &st = sim->stats();
      peak_blocks = std::max(peak_blocks, st.live_blocks);
      peak_runs = std::max(peak_runs, st.live_runs);
      peak_nodes = std::max(peak_nodes, st.live_nodes);
      peak_tips = std::max(peak_tips, st.active_tips);
      if ((f % 16) == 15) {
        uint32_t live_b = 0u;
        const Animation::BranchBlockHeader *b = sim->first_block();
        while (b) {
          if (b->is_live())
            live_b += static_cast<uint32_t>(b->byte_size());
          b = sim->next_block(b);
        }
        peak_live_bytes = std::max(peak_live_bytes, live_b);
      }
    }
    const auto &load_stats = sim->stats();
    std::printf("\n[ForkFest %s %s] liveB=%u/%d blks=%u/%d runs=%u "
                "nodes=%u tips=%u/%d drops=%u\n",
                test_scan ? "Lichtenberg-8s" : "Relay-16s",
                test_scan ? "SCAN" : "PLOT", peak_live_bytes,
                DeviceForkFest::POOL_BYTES, peak_blocks,
                DeviceForkFest::BLOCK_CAP, peak_runs, peak_nodes, peak_tips,
                DeviceForkFest::TIP_CAP,
                load_stats.dropped_spawns + load_stats.dropped_forks +
                    load_stats.dropped_events);
    HS_EXPECT_EQ(load_stats.dropped_spawns, 0u);
    HS_EXPECT_EQ(load_stats.dropped_forks, 0u);
    HS_EXPECT_EQ(load_stats.dropped_events, 0u);
  }

  // Structural switch to a burst configuration must keep respawning bursts cleanly.
  sim->regrow(DeviceForkFest::STORM_PARAMS);
  for (int f = 0; f < 4; ++f)
    sim->advance(1.0f);
  sim->commit_structural(branch_configs::VICSEK_PARAMS);
  bool late_burst_live = false;
  for (int f = 0; f < 480; ++f) {
    sim->advance(1.0f);
    if (f >= 240 && sim->stats().live_nodes > 0u)
      late_burst_live = true;
  }
  HS_EXPECT_TRUE(late_burst_live);
  HS_EXPECT_EQ(sim->stats().dropped_spawns, 0u);
  HS_EXPECT_EQ(sim->stats().dropped_forks, 0u);
  HS_EXPECT_EQ(sim->stats().dropped_events, 0u);
}

} // namespace hs_test::effects_tests
