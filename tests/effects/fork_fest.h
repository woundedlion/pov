/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once
/** @file
 * @brief ForkFest effect tests.
 */

#include <cstdio>
#include <memory>
#include <vector>

#include "effects/ForkFest.h"
#include "tests/effects/fixture.h"

namespace hs_test::effects_tests {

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
      pin_frame_clock(f);
      fx.draw_frame();
      fx.advance_display();
      total_energy += frame_energy<SMALL_W, SMALL_H>(fx);
    }
    HS_EXPECT_GT(total_energy, uint64_t{0});
    hs::clear_mock_time();
  }
}

/** @brief Structural and non-structural edits apply and remain renderable. */
inline void test_fork_fest_param_edits_and_color_modes() {
  reset_globals();
  const ScopedTemporalSampling sampling(true);
  pin_frame_clock(0);
  ForkFest<SMALL_W, SMALL_H> fx;
  fx.init();

  for (int f = 0; f < 6; ++f) {
    pin_frame_clock(f);
    fx.draw_frame();
    fx.advance_display();
  }

  for (int cm = 0; cm < 4; ++cm) {
    HS_EXPECT_EQ(fx.updateParameter("Color Mode", static_cast<float>(cm)),
                 ParamSetResult::APPLIED);
    pin_frame_clock(6 + cm);
    fx.draw_frame();
    fx.advance_display();
  }

  // Structural parameter update triggers commit_structural cleanly.
  HS_EXPECT_EQ(fx.updateParameter("Growth Mode", 2.0f),
               ParamSetResult::APPLIED);
  uint64_t burst_energy = 0;
  for (int f = 10; f < 18; ++f) {
    pin_frame_clock(f);
    fx.draw_frame();
    fx.advance_display();
    burst_energy += frame_energy<SMALL_W, SMALL_H>(fx);
  }
  HS_EXPECT_GT(burst_energy, uint64_t{0});
  hs::clear_mock_time();
}

/** @brief Every authored ForkFest preset produces lit output. */
inline void test_fork_fest_all_presets_render_lit() {
  reset_globals();
  const ScopedTemporalSampling sampling(true);
  pin_frame_clock(0);
  ForkFest<SMALL_W, SMALL_H> fx;
  fx.init();

  for (size_t idx = 0; idx < ForkFest<SMALL_W, SMALL_H>::PRESETS.size();
       ++idx) {
    HS_EXPECT_TRUE(fx.selectPreset(idx));
    uint64_t energy = 0;
    const int base = static_cast<int>(idx) * 24;
    for (int f = 0; f < 24; ++f) {
      pin_frame_clock(base + f);
      fx.draw_frame();
      fx.advance_display();
      energy += frame_energy<SMALL_W, SMALL_H>(fx);
    }
    HS_EXPECT_GT(energy, uint64_t{0});
  }
  hs::clear_mock_time();
}

/** @brief Device ForkFest capacities fit all 9 presets and Relay at 16 seeds with zero drops. */
inline void test_fork_fest_capacities_zero_drops() {
  using DeviceForkFest = ForkFest<288, 144>;
  using DeviceForest = typename DeviceForkFest::Forest;

  std::vector<uint8_t> backing(DeviceForkFest::FOREST_ALLOC_BYTES + 256u);
  Arena arena(backing.data(), backing.size());
  auto sim = std::make_unique<DeviceForest>();
  sim->init(arena, DeviceForkFest::SIM_FPS);

  for (size_t idx = 0; idx < DeviceForkFest::PRESETS.size(); ++idx) {
    sim->regrow(DeviceForkFest::PRESETS[idx].params);
    for (int f = 0; f < 960; ++f)
      sim->advance(1.0f);
    const auto &st = sim->stats();
    HS_EXPECT_EQ(st.dropped_spawns, 0u);
    HS_EXPECT_EQ(st.dropped_forks, 0u);
  }

  // Sizing load from Spec §9: Relay Cascade at 16 seeds (PLOT) and Lichtenberg at 8 seeds (SCAN).
  for (int pass = 0; pass < 2; ++pass) {
    const bool test_scan = (pass == 1);
    Animation::BranchingParams load = test_scan
                                          ? DeviceForkFest::LICHTENBERG_PARAMS
                                          : DeviceForkFest::RELAY_PARAMS;
    load.seeds = test_scan ? 8u : 16u;
    load.stroke = test_scan ? Animation::BranchStroke::SCAN
                            : Animation::BranchStroke::PLOT;
    sim->regrow(load);
    uint32_t peak_live_bytes = 0u, peak_blocks = 0u, peak_runs = 0u;
    uint32_t peak_nodes = 0u, peak_tips = 0u;
    for (int f = 0; f < 960; ++f) {
      sim->advance(1.0f);
      const auto &st = sim->stats();
      if (st.live_blocks > peak_blocks)
        peak_blocks = st.live_blocks;
      if (st.live_runs > peak_runs)
        peak_runs = st.live_runs;
      if (st.live_nodes > peak_nodes)
        peak_nodes = st.live_nodes;
      if (st.active_tips > peak_tips)
        peak_tips = st.active_tips;
      if ((f % 16) == 15) {
        uint32_t live_b = 0u;
        const Animation::BranchBlockHeader *b = sim->first_block();
        while (b) {
          if (b->slot != 0xFFFFu && b->retired_count < b->run_count)
            live_b += static_cast<uint32_t>(b->byte_size());
          b = sim->next_block(b);
        }
        if (live_b > peak_live_bytes)
          peak_live_bytes = live_b;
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
                load_stats.dropped_spawns + load_stats.dropped_forks);
    HS_EXPECT_EQ(load_stats.dropped_spawns, 0u);
    HS_EXPECT_EQ(load_stats.dropped_forks, 0u);
  }

  // Structural switch to a burst preset must keep respawning bursts cleanly.
  sim->regrow(DeviceForkFest::STORM_PARAMS);
  for (int f = 0; f < 4; ++f)
    sim->advance(1.0f);
  sim->commit_structural(DeviceForkFest::VICSEK_PARAMS);
  bool late_burst_live = false;
  for (int f = 0; f < 480; ++f) {
    sim->advance(1.0f);
    if (f >= 240 && sim->stats().live_nodes > 0u)
      late_burst_live = true;
  }
  HS_EXPECT_TRUE(late_burst_live);
  HS_EXPECT_EQ(sim->stats().dropped_spawns, 0u);
  HS_EXPECT_EQ(sim->stats().dropped_forks, 0u);
}

} // namespace hs_test::effects_tests
