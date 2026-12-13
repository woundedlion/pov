/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Death cases for BranchGrowth simulation guards. */

#include "core/animation/branch_growth.h"
#include "core/render/scan/branch_forest.h"
#include "tests/death/context.h"
#include "tests/death/fixtures.h"

namespace hs_test::death_tests {

/// Small simulation for exercising BranchGrowth guards.
using DeathBranchSim = Animation::BranchGrowth<144, 4096, 16, 16, 64>;

/**
 * @brief Initializes a simulation with a fresh block for guard checks.
 * @param sim Uninitialized simulation.
 * @param stroke Stroke mode for the initial block.
 */
inline void make_death_branch_sim(DeathBranchSim &sim,
                                  Animation::BranchStroke stroke) {
  static uint8_t buf[32768];
  static Arena arena(buf, sizeof(buf));
  sim.init(arena, 16.0f);
  Animation::BranchingParams p{};
  p.stroke = stroke;
  p.seeds = 1;
  p.subdivisions = 2;
  p.fork_depth = 0;
  sim.regrow(p);
}

/** @brief BranchGrowth::init traps when called a second time. */
inline void case_branch_growth_double_init() {
  static uint8_t buf[32768];
  Arena arena(buf, sizeof(buf));
  DeathBranchSim sim;
  sim.init(arena, 16.0f);
  sim.init(arena, 16.0f);
}

/** @brief BranchGrowth::init rejects non-positive frame rate. */
inline void case_branch_growth_bad_fps() {
  static uint8_t buf[32768];
  Arena arena(buf, sizeof(buf));
  DeathBranchSim sim;
  sim.init(arena, 0.0f);
}

/** @brief BranchGrowth::regrow traps before init. */
inline void case_branch_growth_regrow_before_init() {
  DeathBranchSim sim;
  sim.regrow(Animation::BranchingParams{});
}

/** @brief BranchGrowth::commit_structural traps before init. */
inline void case_branch_growth_commit_before_init() {
  DeathBranchSim sim;
  sim.commit_structural(Animation::BranchingParams{});
}

/** @brief BranchGrowth::advance traps before init. */
inline void case_branch_growth_advance_before_init() {
  DeathBranchSim sim;
  sim.advance(1.0f);
}

/** @brief BranchGrowth::advance traps when its clock delta is too large. */
inline void case_branch_growth_advance_fails_on_large_delta() {
  DeathBranchSim sim;
  make_death_branch_sim(sim, Animation::BranchStroke::PLOT);
  sim.advance(opaque(1.0e30f));
}

/** @brief BranchGrowth::handle traps when slot >= BLOCK_CAP. */
inline void case_branch_growth_handle_oob() {
  DeathBranchSim sim;
  make_death_branch_sim(sim, Animation::BranchStroke::PLOT);
  (void)sim.handle(16u);
}

/** @brief BranchGrowth::run_header traps when run index is out of range. */
inline void case_branch_growth_run_header_oob() {
  DeathBranchSim sim;
  make_death_branch_sim(sim, Animation::BranchStroke::PLOT);
  const auto *blk = sim.first_block();
  (void)sim.run_header(*blk, blk->run_count);
}

/** @brief scan_group_record rejects Plot blocks. */
inline void case_branch_growth_scan_group_on_plot() {
  DeathBranchSim sim;
  make_death_branch_sim(sim, Animation::BranchStroke::PLOT);
  const auto *blk = sim.first_block();
  (void)sim.scan_group_record(*blk, 0u);
}

/** @brief scan_joined_entries rejects Plot blocks. */
inline void case_branch_growth_scan_joined_on_plot() {
  DeathBranchSim sim;
  make_death_branch_sim(sim, Animation::BranchStroke::PLOT);
  const auto *blk = sim.first_block();
  (void)sim.scan_joined_entries(*blk, 0u);
}

/** @brief read_plot_node traps when node index >= run node_count. */
inline void case_branch_growth_read_plot_node_oob() {
  DeathBranchSim sim;
  make_death_branch_sim(sim, Animation::BranchStroke::PLOT);
  const auto *blk = sim.first_block();
  const auto &rh = sim.run_header(*blk, 0u);
  (void)sim.read_plot_node(*blk, 0u, rh.node_count);
}

/** @brief read_scan_node rejects Plot blocks. */
inline void case_branch_growth_read_scan_node_on_plot() {
  DeathBranchSim sim;
  make_death_branch_sim(sim, Animation::BranchStroke::PLOT);
  const auto *blk = sim.first_block();
  (void)sim.read_scan_node(*blk, 0u, 0u);
}

/** @brief read_scan_node traps when node index >= run node_count. */
inline void case_branch_growth_read_scan_node_oob() {
  DeathBranchSim sim;
  make_death_branch_sim(sim, Animation::BranchStroke::SCAN);
  const auto *blk = sim.first_block();
  const auto &rh = sim.run_header(*blk, 0u);
  (void)sim.read_scan_node(*blk, 0u, rh.node_count);
}

/** @brief set_scan_limits rejects run_limit outside [2, 64]. */
inline void case_branch_growth_scan_limits_bad_run() {
  DeathBranchSim sim;
  sim.set_scan_limits(static_cast<uint8_t>(opaque(1)), 8u, 1u);
}

/** @brief set_scan_limits rejects join_limit > 32. */
inline void case_branch_growth_scan_limits_bad_join() {
  DeathBranchSim sim;
  sim.set_scan_limits(16u, static_cast<uint8_t>(opaque(33)), 1u);
}

/** @brief BranchForest rejects Scan limits above the draw capacity. */
inline void case_scan_branch_forest_capacity() {
  constexpr int W = 32, H = 16;
  DeathBranchSim sim;
  make_death_branch_sim(sim, Animation::BranchStroke::SCAN);
  DeathEffect effect(W, H);
  Canvas canvas(effect);
  Pipeline<W, H, Filter::Screen::AntiAlias<W, H>> pipeline;
  auto shade = [](Animation::BranchFadeCurve, float, float, float, float,
                  uint8_t, float) { return Color4{}; };
  Scan::BranchForest::draw<W, H>(sim, pipeline, canvas, {}, shade);
  death_admitted();
  sim.set_scan_limits(
      Animation::BRANCH_DEFAULT_SCAN_RUN,
      opaque<uint8_t>(Animation::BRANCH_DEFAULT_SCAN_JOIN_LIMIT + 1u));
  Scan::BranchForest::draw<W, H>(sim, pipeline, canvas, {}, shade);
}

} // namespace hs_test::death_tests
