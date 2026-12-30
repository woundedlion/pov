/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Fixed-capacity spherical branching growth tests. */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <memory>
#include <vector>

#include "core/animation/branch_growth.h"
#include "effects/ForkFest.h"
#include "targets/wasm/branch_growth_sim.h"
#include "tests/branch_configs.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "tests/vec_test_util.h"

namespace hs_test {
namespace branch_growth_tests {

using Animation::BRANCH_BURST_WAIT_FRACTION;
using Animation::BRANCH_DEFAULT_SCAN_JOIN_LIMIT;
using Animation::BRANCH_DEFAULT_SCAN_RUN;
using Animation::BRANCH_DEFAULT_SCAN_SIDESHOOT_RESERVE;
using Animation::BRANCH_NO_SLOT;
using Animation::BRANCH_REBASE_THRESHOLD;
using Animation::BRANCH_TIME_SCALE;
using Animation::BranchBlockHeader;
using Animation::BranchEvent;
using Animation::BranchEventKind;
using Animation::BranchFadeCurve;
using Animation::BranchGrowth;
using Animation::BranchGrowthMode;
using Animation::BranchingParams;
using Animation::BranchJoinedEntry;
using Animation::BranchMidpointMode;
using Animation::BranchNoiseField;
using Animation::BranchNoiseType;
using Animation::BranchPlotNode;
using Animation::BranchRootLayout;
using Animation::BranchRunHeader;
using Animation::BranchScanGroupRecord;
using Animation::BranchScanNode;
using Animation::BranchSteeringMode;
using Animation::BranchStroke;
using Animation::BranchTip;

/// Simulation with reduced pool and table capacities.
using TestSim = BranchGrowth<144, 65536, 128, 128, 256>;
/// Shipping presets and simulation capacities for the Phantasm.
using ForkFestFixture = ForkFest<288, 144>;

/**
 * @brief Heap-backed simulation fixture.
 * @tparam SimT BranchGrowth specialization under test.
 */
template <typename SimT> struct OwnedSim {
  std::vector<uint8_t> backing; ///< Owned arena storage.
  Arena arena;                  ///< Allocator over the backing storage.
  std::unique_ptr<SimT> sim;    ///< Simulation initialized with the arena.

  /**
   * @brief Initializes a simulation with dedicated arena storage.
   * @param arena_bytes Size of the backing storage.
   * @param fps Simulation frames per second.
   */
  OwnedSim(size_t arena_bytes = sizeof(SimT) + 262144u, float fps = 16.0f)
      : backing(arena_bytes), arena(backing.data(), backing.size()),
        sim(std::make_unique<SimT>()) {
    sim->init(arena, fps);
  }
};

/** @brief The workbench fits each branch configuration for 480 frames in either stroke. */
inline void test_workbench_preset_capacity() {
  using Sim = wasm_branch::WorkbenchBranchSim;
  using Forest = ForkFestFixture::Forest;
  static_assert(Sim::POOL_CAPACITY == Forest::POOL_CAPACITY);
  static_assert(Sim::BLOCK_CAPACITY == Forest::BLOCK_CAPACITY);
  static_assert(Sim::TIP_CAPACITY == Forest::TIP_CAPACITY);
  static_assert(Sim::EVENT_CAPACITY == Forest::EVENT_CAPACITY);
  OwnedSim<Sim> owned(wasm_branch::ARENA_BYTES);
  struct Config {
    const char *name;
    const BranchingParams &params;
  };
  static constexpr Config CONFIGS[] = {
      {"Storm", ForkFestFixture::STORM_PARAMS},
      {"Relay", branch_configs::RELAY_PARAMS},
      {"Tendrils", branch_configs::TENDRILS_PARAMS},
      {"Cesaro", branch_configs::CESARO_PARAMS},
      {"Meander", branch_configs::MEANDER_PARAMS},
      {"Vicsek", branch_configs::VICSEK_PARAMS},
      {"Romanesco", branch_configs::ROMANESCO_PARAMS},
      {"Lichtenberg", branch_configs::LICHTENBERG_PARAMS},
      {"Mycelium", branch_configs::MYCELIUM_PARAMS},
  };
  for (const auto &config : CONFIGS) {
    HS_CONTEXT(config.name);
    for (auto stroke : {BranchStroke::PLOT, BranchStroke::SCAN}) {
      HS_CONTEXT("stroke", static_cast<int>(stroke));
      auto params = config.params;
      params.stroke = stroke;
      owned.sim->regrow(params);
      for (int frame = 0; frame < 480; ++frame)
        owned.sim->advance(1.0f);
      const auto &stats = owned.sim->stats();
      HS_EXPECT_EQ(stats.dropped_spawns, 0u);
      HS_EXPECT_EQ(stats.dropped_forks, 0u);
      HS_EXPECT_EQ(stats.dropped_events, 0u);
    }
  }
}

/** @brief A late chain end preserves growth in a recycled block slot. */
inline void test_late_chain_end_preserves_recycled_block() {
  OwnedSim<ForkFestFixture::Forest> owned(ForkFestFixture::FOREST_ALLOC_BYTES +
                                          262144u);
  auto &sim = *owned.sim;
  auto params = ForkFestFixture::STORM_PARAMS;
  params.growth_mode = BranchGrowthMode::CONTINUOUS;
  params.subdivisions = 0;
  params.span_arc = 2.4f;
  params.growth_speed = 0.1f;
  params.fade_seconds = 0.4f;
  sim.regrow(params);

  std::array<uint32_t, ForkFestFixture::Forest::BLOCK_CAPACITY> serials{};
  bool reused = false;
  for (int frame = 0; frame < 512; ++frame) {
    sim.advance(1.0f);
    for (const auto &tip : sim.tip_pool()) {
      if (!tip.active() || !tip.growing() || tip.reserved_nodes == 0u)
        continue;
      const auto *block = sim.block_by_slot(
          tip.block_slot, sim.handle(tip.block_slot).generation);
      HS_EXPECT_TRUE(block && block->is_growing());
      if (!block || !block->is_growing())
        return;
      auto &serial = serials[tip.block_slot];
      reused |= serial != 0u && serial != block->serial;
      serial = block->serial;
    }
  }
  HS_EXPECT_TRUE(reused);
}

/** @brief Forks beyond the planned start-offset range count as dropped. */
inline void test_late_planned_forks() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  BranchingParams p{};
  p.seeds = 1;
  p.subdivisions = 3;
  p.fork_depth = 1;
  p.midpoint_fork = 1.0f;
  p.termination_chance = 0.0f;
  p.growth_speed = 0.1f;
  p.span_arc = 2.4f;
  p.interval_jitter = 0.0f;
  p.noise_type = BranchNoiseType::NONE;
  p.steering_mode = BranchSteeringMode::DEFLECT;
  sim.regrow(p);

  const auto *root = sim.first_block();
  HS_EXPECT_TRUE(root);
  if (!root)
    return;
  uint32_t late_forks = 0;
  for (uint8_t r = 0; r < root->run_count; ++r) {
    const auto &run = sim.run_header(*root, r);
    if (run.is_dead() && !run.is_continuation() &&
        run.parent_run != BranchRunHeader::NO_PARENT) {
      HS_EXPECT_EQ(run.start_offset, UINT16_MAX);
      ++late_forks;
    }
  }
  HS_EXPECT_GT(late_forks, 0u);
  HS_EXPECT_EQ(sim.stats().dropped_forks, late_forks);
}

/** @brief A refused fork counts itself and every fork nested under it. */
inline void test_refused_fork_counts_nested_forks() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  BranchingParams p{};
  p.growth_mode = BranchGrowthMode::BURST;
  p.seeds = 1;
  p.max_active_tips = 1;
  p.subdivisions = 3;
  p.fork_depth = 2;
  p.midpoint_fork = 1.0f;
  p.termination_chance = 0.0f;
  p.growth_speed = 0.3f;
  p.span_arc = 1.0f;
  p.fade_seconds = 8.0f;
  p.fork_ttl = 1.0f;
  p.noise_type = BranchNoiseType::NONE;
  p.steering_mode = BranchSteeringMode::DEFLECT;
  sim.regrow(p);

  const auto *root = sim.first_block();
  HS_EXPECT_TRUE(root);
  if (!root)
    return;
  const uint32_t serial = root->serial;
  struct Run {
    bool fork = false, nested = false, dead = false;
  };
  std::vector<Run> runs(root->run_count);
  uint8_t max_generation = 0;
  HS_EXPECT_EQ(root->retired_count, 0u);
  for (uint8_t r = root->retired_count; r < root->run_count; ++r) {
    const auto &run = sim.run_header(*root, r);
    max_generation = std::max(max_generation, run.generation());
    runs[r] = {!run.is_continuation(), run.generation() > 1u, run.is_dead()};
  }
  HS_EXPECT_EQ(max_generation, root->depth_norm_scale_u8);

  uint32_t refused = 0, nested = 0;
  uint32_t dropped = sim.stats().dropped_forks;
  for (int frame = 0; frame < 24; ++frame) {
    sim.advance(1.0f);
    root = sim.first_block();
    HS_EXPECT_TRUE(root && root->serial == serial);
    if (!root || root->serial != serial)
      return;
    uint32_t newly_dead = 0;
    for (uint8_t r = 0; r < root->run_count; ++r) {
      // No live run fades out within these frames.
      const bool dead =
          r < root->retired_count || sim.run_header(*root, r).is_dead();
      if (!dead || runs[r].dead)
        continue;
      runs[r].dead = true;
      if (!runs[r].fork)
        continue;
      ++newly_dead;
      nested += runs[r].nested;
    }
    HS_EXPECT_EQ(sim.stats().dropped_forks - dropped, newly_dead);
    dropped = sim.stats().dropped_forks;
    refused += newly_dead;
  }
  HS_EXPECT_GT(refused, nested);
  HS_EXPECT_GT(nested, 0u);
}

/** @brief A single planned block can report more than 255 dropped forks. */
inline void test_planned_fork_overflow_count() {
  OwnedSim<TestSim> owned;
  BranchingParams params{};
  params.seeds = 1;
  params.branches = 6;
  params.fork_depth = 5;
  params.midpoint_fork = 1.0f;
  params.termination_chance = 0.0f;
  params.steering_mode = BranchSteeringMode::DEFLECT;
  params.noise_type = BranchNoiseType::NONE;
  owned.sim->regrow(params);
  HS_EXPECT_EQ(owned.sim->stats().live_blocks, 1u);
  HS_EXPECT_GT(owned.sim->stats().dropped_forks, 255u);
}

/** @brief The live tip limit counts every refused child of a split. */
inline void test_apical_tip_limit_drops() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  BranchingParams p{};
  p.growth_mode = BranchGrowthMode::BURST;
  p.root_layout = BranchRootLayout::SCATTER;
  p.seeds = 2;
  p.max_active_tips = 2;
  p.branches = 3;
  p.max_depth = 2;
  p.fork_depth = 0;
  p.noise_type = BranchNoiseType::NONE;
  sim.regrow(p);
  HS_EXPECT_EQ(sim.stats().growing_chains, 2u);
  HS_EXPECT_EQ(sim.stats().dropped_spawns, 0u);

  p.max_active_tips = 1;
  sim.set_params(p);
  for (int frame = 0; frame < 64 && sim.stats().max_generation == 0u; ++frame)
    sim.advance(1.0f);
  HS_EXPECT_EQ(sim.stats().max_generation, 1u);
  HS_EXPECT_EQ(sim.stats().growing_chains, 1u);
  HS_EXPECT_EQ(sim.stats().dropped_spawns, 2u * p.branches - 1u);
}

/** @brief Steered and planned forks honor the live tip limit. */
inline void test_side_shoots_honor_tip_limit() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  BranchingParams params{};
  params.midpoint_fork = 1.0f;
  params.span_arc = 1.0f;
  params.growth_speed = 0.3f;
  params.seeds = 1;
  params.max_active_tips = 1;
  params.noise_type = BranchNoiseType::NONE;
  for (uint8_t subdivisions : {0, 3}) {
    HS_CONTEXT("subdivisions", subdivisions);
    params.subdivisions = subdivisions;
    params.fork_depth = subdivisions ? 1 : 2;
    if (subdivisions)
      params.steering_mode = BranchSteeringMode::DEFLECT;
    sim.regrow(params);
    HS_EXPECT_EQ(sim.stats().dropped_forks, 0u);
    for (int frame = 0; frame < 120; ++frame) {
      sim.advance(1.0f);
      HS_EXPECT_LE(sim.stats().growing_chains, params.max_active_tips);
    }
    HS_EXPECT_GT(sim.stats().dropped_forks, 0u);
  }
}

/** @brief Nested steered shoots reach frame end even in recycled tip slots. */
inline void test_steered_side_shoots_reach_frame_end() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  BranchingParams params{};
  params.seed = 16;
  params.subdivisions = 0;
  params.fork_depth = 2;
  params.midpoint_fork = 1.0f;
  params.interval_jitter = 0.0f;
  params.growth_speed = 4.0f;
  params.noise_type = BranchNoiseType::NONE;
  sim.regrow(params);
  bool nested = false;
  for (int frame = 0; frame < 64; ++frame) {
    sim.advance(1.0f);
    for (const auto &tip : sim.tip_pool()) {
      if (!tip.active() || !tip.growing() || tip.reserved_nodes == 0u)
        continue;
      nested |= tip.fork_order == 2u;
      HS_EXPECT_GT(tip.path_time_q8, sim.frame_end_q8());
    }
  }
  HS_EXPECT_TRUE(nested);
}

/** @brief A steered shoot starting past the frame end counts only as growing. */
inline void test_steered_side_shoots_are_not_scheduled() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  BranchingParams params{};
  params.seed = 16;
  params.subdivisions = 0;
  params.fork_depth = 2;
  params.midpoint_fork = 1.0f;
  params.growth_speed = 4.0f;
  params.noise_type = BranchNoiseType::NONE;
  sim.regrow(params);
  bool late_start = false;
  for (int frame = 0; frame < 64; ++frame) {
    sim.advance(1.0f);
    for (const auto *block = sim.first_block(); block;
         block = sim.next_block(block))
      late_start |= block->is_live() && block->is_growing() &&
                    block->dropped_count == 0u &&
                    sim.run_start_q8(*block, sim.run_header(*block, 0u)) >
                        sim.frame_end_q8();
    HS_EXPECT_EQ(sim.stats().scheduled_chains, 0u);
  }
  HS_EXPECT_TRUE(late_start);
}

/** @brief Octahedral unit sphere encoding round-trips tightly across directions. */
inline void test_octahedral_round_trip() {
  uint32_t rng = 0x12345678u;
  float max_err = 0.0f;
  for (int i = 0; i < 512; ++i) {
    const float z =
        -1.0f + 2.0f * (static_cast<float>(xorshift32(rng)) / 4294967295.0f);
    const float a =
        math::TWO_PI_F * (static_cast<float>(xorshift32(rng)) / 4294967295.0f);
    const float r = sqrtf(fmaxf(0.0f, 1.0f - z * z));
    const math::Vector v(r * cosf(a), z, r * sinf(a));
    int16_t ox = 0, oy = 0;
    Animation::branch_encode_octahedral(v, ox, oy);
    const math::Vector d = Animation::branch_decode_octahedral(ox, oy);
    const float err = (d - v).length();
    if (err > max_err)
      max_err = err;
    HS_EXPECT_NEAR(d.length(), 1.0f, 1e-4f);
  }
  // 16-bit octahedral cell width < 2e-4 rad.
  HS_EXPECT_LT(max_err, 2e-4f);
}

/** @brief Event total order breaks ties identically by time, kind, serial, ordinal. */
inline void test_event_total_order() {
  const BranchEvent end_ev{100u, 5u, 1u, BranchEventKind::CHAIN_END, 0u};
  const BranchEvent fs_ev{100u, 1u, 1u, BranchEventKind::FORK_START, 0u};
  const BranchEvent fe_ev{100u, 1u, 1u, BranchEventKind::FORK_END, 0u};
  const BranchEvent sp_ev{100u, 3u, 1u, BranchEventKind::SIM_SPAWN, 0u};
  const BranchEvent br_ev{100u, 4u, 1u, BranchEventKind::BURST_RESPAWN, 0u};

  HS_EXPECT_TRUE(end_ev.precedes(fs_ev));
  HS_EXPECT_TRUE(fs_ev.precedes(fe_ev));
  HS_EXPECT_TRUE(fe_ev.precedes(sp_ev));
  HS_EXPECT_TRUE(sp_ev.precedes(br_ev));

  const BranchEvent s1{100u, 1u, 0u, BranchEventKind::CHAIN_END, 2u};
  const BranchEvent s2{100u, 2u, 0u, BranchEventKind::CHAIN_END, 0u};
  const BranchEvent s1b{100u, 1u, 0u, BranchEventKind::CHAIN_END, 5u};
  HS_EXPECT_TRUE(s1.precedes(s2));
  HS_EXPECT_TRUE(s1.precedes(s1b));
  HS_EXPECT_FALSE(s1b.precedes(s1));
}

/** @brief Fast rigid runs preserve cumulative hop times at one-Q8 precision. */
inline void test_fast_hops_accumulate_at_unit_precision() {
  OwnedSim<TestSim> fast;
  BranchingParams params = ForkFestFixture::STORM_PARAMS;
  params.subdivisions = 5;
  params.growth_speed = 3.0f;
  fast.sim->regrow(params);
  fast.sim->advance(4.0f);

  const BranchBlockHeader *block = fast.sim->first_block();
  HS_EXPECT_TRUE(block);
  if (!block)
    return;

  uint8_t run_idx = 0;
  for (; run_idx < block->run_count; ++run_idx) {
    if (fast.sim->run_header(*block, run_idx).node_count > 1u)
      break;
  }
  HS_EXPECT_LT(run_idx, block->run_count);
  if (run_idx == block->run_count)
    return;

  const BranchRunHeader &run = fast.sim->run_header(*block, run_idx);
  HS_EXPECT_EQ(run.time_unit_code, uint8_t{0});
  std::array<uint32_t, Animation::BRANCH_PLOT_RUN_NODES> births{};
  fast.sim->decode_run_births(*block, run_idx, births.data());
  const uint32_t start = fast.sim->run_start_q8(*block, run);
  uint32_t cumulative = start;
  for (uint8_t node = 0; node < run.node_count; ++node) {
    cumulative += fast.sim->read_plot_node(*block, run_idx, node).hop_units;
    HS_EXPECT_EQ(births[node], cumulative);
  }
  HS_EXPECT_GT(cumulative, start);
}

/** @brief Packed parent births stay within half a time unit of planned run starts. */
inline void test_planned_hops_match_child_starts() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  BranchingParams params = ForkFestFixture::STORM_PARAMS;
  params.subdivisions = 5;
  params.growth_speed = 0.3f;
  sim.regrow(params);

  bool checked_coarse_unit = false;
  for (const auto *block = sim.first_block(); block;
       block = sim.next_block(block)) {
    for (uint8_t r = 0; r < block->run_count; ++r) {
      const auto &run = sim.run_header(*block, r);
      if (run.parent_run == BranchRunHeader::NO_PARENT)
        continue;
      HS_CONTEXT("run", r);
      const auto &parent = sim.run_header(*block, run.parent_run);
      uint32_t birth = 0;
      sim.read_plot_node(*block, run.parent_run, run.parent_node, birth);
      const int32_t error =
          static_cast<int32_t>(birth - sim.run_start_q8(*block, run));
      HS_EXPECT_LE(std::abs(error),
                   static_cast<int32_t>(parent.time_unit_q8() / 2u));
      checked_coarse_unit |= parent.time_unit_q8() > 1u;
    }
  }
  HS_EXPECT_TRUE(checked_coarse_unit);
}

/** @brief Steered Scan member births follow the analytic tip clock. */
inline void test_steered_births_track_tip_time() {
  OwnedSim<ForkFestFixture::Forest> owned(ForkFestFixture::FOREST_ALLOC_BYTES +
                                          256u);
  auto &sim = *owned.sim;
  for (auto params :
       {branch_configs::TENDRILS_PARAMS, branch_configs::ROMANESCO_PARAMS,
        branch_configs::MYCELIUM_PARAMS}) {
    params.stroke = BranchStroke::SCAN;
    sim.regrow(params);
    int observed = 0;
    std::array<uint32_t, Animation::BRANCH_PLOT_RUN_NODES> births{};
    for (int frame = 0; frame < 64; ++frame) {
      sim.advance(1.0f);
      for (const BranchTip &tip : sim.tip_pool()) {
        if (!tip.active() || !tip.growing())
          continue;
        const auto *block = sim.block_by_slot(
            tip.block_slot, sim.handle(tip.block_slot).generation);
        HS_EXPECT_TRUE(block);
        if (!block)
          continue;
        const auto &run = sim.run_header(*block, tip.run_index);
        if (run.node_count < 2u)
          continue;
        sim.decode_run_births(*block, tip.run_index, births.data());
        const int32_t error = static_cast<int32_t>(births[run.node_count - 1u] -
                                                   tip.path_time_q8);
        HS_EXPECT_LE(std::abs(error), 1);
        ++observed;
      }
      for (auto *block = sim.first_block(); block;
           block = sim.next_block(block)) {
        if (!block->is_live())
          continue;
        for (uint8_t r = block->retired_count; r < block->run_count; ++r) {
          const auto &run = sim.run_header(*block, r);
          sim.decode_run_births(*block, r, births.data());
          uint32_t previous = sim.run_start_q8(*block, run);
          for (uint8_t i = run.owns_first() ? 1u : 0u; i < run.node_count;
               ++i) {
            if (sim.read_plot_node(*block, r, i).member_end()) {
              HS_EXPECT_GT(births[i], previous);
              previous = births[i];
            }
          }
        }
      }
    }
    HS_EXPECT_GE(observed, 16);
  }
}

/** @brief Finds the first active tip still growing.
 * @param sim Simulation to inspect.
 * @return Borrowed tip or null if none is growing. */
inline const BranchTip *first_growing_tip(const TestSim &sim) {
  for (const BranchTip &tip : sim.tip_pool())
    if (tip.active() && tip.growing())
      return &tip;
  return nullptr;
}

/** @brief A steered node born before its run's decoded start lands on that
 *         start. */
inline void test_steered_continuation_birth_after_slowdown() {
  constexpr uint8_t RUN_NODES = 14;
  int early = 0;
  for (const int speed_tenths : {16, 20, 26, 34, 44, 60}) {
    HS_CONTEXT("launch speed tenths", speed_tenths);
    OwnedSim<TestSim> owned;
    auto &sim = *owned.sim;
    sim.set_scan_limits(RUN_NODES, BRANCH_DEFAULT_SCAN_JOIN_LIMIT);
    BranchingParams p{};
    p.growth_mode = BranchGrowthMode::BURST;
    p.root_layout = BranchRootLayout::SINGLE;
    p.stroke = BranchStroke::SCAN;
    p.seeds = 1;
    p.max_depth = 1;
    p.subdivisions = 0;
    p.fork_depth = 0;
    p.interval_jitter = 0.0f;
    // The last run holds one node, reached by a hop of about one tick.
    p.span_arc = (RUN_NODES - 1) * Animation::BRANCH_MAX_ARC_STEP + 1.5e-5f;
    p.growth_speed = 0.1f * speed_tenths;
    p.fade_seconds = 50.0f;
    p.noise_type = BranchNoiseType::NONE;
    sim.regrow(p);
    p.growth_speed = 0.05f;
    sim.set_params(p);

    const BranchTip *root = first_growing_tip(sim);
    HS_EXPECT_TRUE(root != nullptr);
    if (!root)
      continue;
    // Stepping to each hop's time leaves the chain end pending.
    uint32_t now = 0u;
    for (int hop = 0; hop < RUN_NODES && root->run_index == 0u; ++hop) {
      const uint32_t due = root->path_time_q8;
      sim.advance(static_cast<float>(due - now) / Animation::BRANCH_TIME_SCALE);
      now = due;
    }
    HS_EXPECT_EQ(root->run_index, 1u);
    const auto *block = sim.block_by_slot(
        root->block_slot, sim.handle(root->block_slot).generation);
    HS_EXPECT_TRUE(block != nullptr);
    if (root->run_index != 1u || !block)
      continue;
    const auto &run = sim.run_header(*block, 1u);
    HS_EXPECT_EQ(run.node_count, 1u);
    const int32_t half_unit = static_cast<int32_t>(run.time_unit_q8() / 2u);
    const int32_t lead = static_cast<int32_t>(sim.run_start_q8(*block, run) -
                                              root->path_time_q8);
    early += lead > half_unit;
    std::array<uint32_t, Animation::BRANCH_PLOT_RUN_NODES> births{};
    sim.decode_run_births(*block, 1u, births.data());
    const int32_t error = static_cast<int32_t>(births[0] - root->path_time_q8);
    const uint32_t start_unit = sim.run_header(*block, 0u).time_unit_q8();
    HS_EXPECT_LE(std::abs(error),
                 std::max(half_unit, static_cast<int32_t>(start_unit / 2u)));
  }
  HS_EXPECT_GT(early, 0);
}

/** @brief Slowing an active chain widens its packed hops without clipping time. */
inline void test_steered_speed_edit() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  auto params = branch_configs::TENDRILS_PARAMS;
  params.stroke = BranchStroke::SCAN;
  sim.regrow(params);
  sim.advance(1.0f);
  params.growth_speed = 0.05f;
  sim.set_params(params);
  sim.advance(1.0f);
  int observed = 0;
  for (const BranchTip &tip : sim.tip_pool()) {
    if (!tip.active() || !tip.growing())
      continue;
    const auto *block = sim.block_by_slot(
        tip.block_slot, sim.handle(tip.block_slot).generation);
    HS_EXPECT_TRUE(block);
    if (!block)
      continue;
    const auto &run = sim.run_header(*block, tip.run_index);
    std::array<uint32_t, Animation::BRANCH_PLOT_RUN_NODES> births{};
    sim.decode_run_births(*block, tip.run_index, births.data());
    const int32_t error =
        static_cast<int32_t>(births[run.node_count - 1u] - tip.path_time_q8);
    HS_EXPECT_LE(std::abs(error),
                 static_cast<int32_t>(run.time_unit_q8() / 2u));
    ++observed;
  }
  HS_EXPECT_GT(observed, 0);
}

/** @brief Steered chains seal before opening an unrepresentable continuation. */
inline void test_steered_continuation_stops_at_time_limit() {
  for (BranchStroke stroke : {BranchStroke::PLOT, BranchStroke::SCAN}) {
    OwnedSim<TestSim> owned;
    auto &sim = *owned.sim;
    sim.set_scan_limits(Animation::BRANCH_PLOT_RUN_NODES,
                        BRANCH_DEFAULT_SCAN_JOIN_LIMIT);
    BranchingParams p{};
    p.growth_mode = BranchGrowthMode::BURST;
    p.root_layout = BranchRootLayout::SINGLE;
    p.stroke = stroke;
    p.seeds = 1;
    p.max_depth = 2;
    p.subdivisions = 0;
    p.fork_depth = 0;
    p.interval_jitter = 0.0f;
    p.span_arc = 2.0f;
    p.growth_speed = 0.08f;
    p.fade_seconds = 50.0f;
    p.noise_type = BranchNoiseType::NONE;
    sim.regrow(p);

    for (int frame = 0; frame < 480; ++frame)
      sim.advance(1.0f);

    const auto *root = sim.first_block();
    HS_EXPECT_TRUE(root && root->is_live());
    if (!root || !root->is_live())
      continue;
    const auto &first_run = sim.run_header(*root, 0u);
    HS_EXPECT_EQ(first_run.node_count, Animation::BRANCH_PLOT_RUN_NODES);
    std::array<uint32_t, Animation::BRANCH_PLOT_RUN_NODES> births{};
    sim.decode_run_births(*root, 0u, births.data());
    HS_EXPECT_GT(births.back() - root->base_time, uint32_t{UINT16_MAX});
    HS_EXPECT_TRUE(
        sim.read_plot_node(*root, 0u, first_run.node_count - 1u).member_end());
    HS_EXPECT_FALSE(root->is_growing());
    HS_EXPECT_EQ(sim.stats().live_runs, 1u);
    HS_EXPECT_EQ(sim.stats().live_blocks, 1u);
    HS_EXPECT_EQ(sim.stats().dropped_spawns, p.branches);
  }
}

/** @brief A seeded unit draw stays below one at the largest hash. */
inline void test_seeded_unit_stays_below_one() {
  constexpr uint32_t MAX_HASH_SEED = 0x331da083u;
  HS_EXPECT_EQ(Animation::branch_mix_seed(MAX_HASH_SEED, 0u), UINT32_MAX);
  HS_EXPECT_LT(Animation::branch_seeded_unit(MAX_HASH_SEED, 0u), 1.0f);
}

/** @brief NONE skips noise evaluation, and each other type evaluates its own field in range. */
inline void test_noise_field_contracts() {
  BranchingParams p = ForkFestFixture::STORM_PARAMS;
  p.noise_type = BranchNoiseType::NONE;
  BranchNoiseField nf;
  nf.configure(p);
  const math::Vector u(1.0f, 0.0f, 0.0f);
  const math::Vector h(0.0f, 1.0f, 0.0f);
  uint32_t evals = 0u;
  HS_EXPECT_NEAR(nf.sample_scalar(u, p.noise_scale, math::Vector{}, &evals),
                 0.0f, 1e-6f);
  HS_EXPECT_EQ(evals, 0u);

  for (BranchNoiseType nt :
       {BranchNoiseType::SIMPLEX, BranchNoiseType::CURL,
        BranchNoiseType::RIDGED, BranchNoiseType::WARPED}) {
    HS_CONTEXT("noise type", static_cast<int>(nt));
    p.noise_type = nt;
    nf.configure(p);
    evals = 0u;
    float s = 0.0f, fh = 0.0f, fb = 0.0f;
    nf.sample_tangent_field(u, h, p.noise_scale,
                            math::noise_sphere_loop_offset(0.25f), true, s, fh,
                            fb, &evals);
    HS_EXPECT_TRUE(std::isfinite(s) && s >= -1.0f && s <= 1.0f);
    HS_EXPECT_TRUE(std::isfinite(fh) && std::isfinite(fb));
    HS_EXPECT_GT(evals, 0u);
  }

  p.octaves = 1;
  const auto sample = [&](BranchNoiseType type, const math::Vector &point) {
    p.noise_type = type;
    nf.configure(p);
    return nf.sample_scalar(point, p.noise_scale,
                            math::noise_sphere_loop_offset(0.25f));
  };
  int warped_points = 0;
  for (const auto &point : {math::X_AXIS, math::Y_AXIS, math::Z_AXIS,
                            -math::X_AXIS, -math::Y_AXIS, -math::Z_AXIS}) {
    const float simplex = sample(BranchNoiseType::SIMPLEX, point);
    HS_EXPECT_NEAR(sample(BranchNoiseType::RIDGED, point),
                   1.0f - 2.0f * std::fabs(simplex), 1e-5f);
    warped_points +=
        std::fabs(sample(BranchNoiseType::WARPED, point) - simplex) > 0.05f;
  }
  HS_EXPECT_GT(warped_points, 0);
}

/** @brief Simplex flow matches a central-difference gradient on the heading and
 *         lateral axes, and curl flow is that gradient a quarter turn on. */
inline void test_tangent_flow_matches_gradient() {
  BranchingParams p = ForkFestFixture::STORM_PARAMS;
  BranchNoiseField simplex, curl;
  p.noise_type = BranchNoiseType::SIMPLEX;
  simplex.configure(p);
  p.noise_type = BranchNoiseType::CURL;
  curl.configure(p);

  constexpr float STENCIL_TOLERANCE = 0.2f;
  const float step = math::NOISE_STENCIL_RADIUS / p.noise_scale;
  const auto offset = math::noise_sphere_loop_offset(0.25f);
  int lateral_points = 0;
  for (const auto &point : {math::X_AXIS, math::Z_AXIS, -math::X_AXIS}) {
    float scalar, grad_h, grad_b, curl_h, curl_b;
    simplex.sample_tangent_field(point, math::Y_AXIS, p.noise_scale, offset,
                                 true, scalar, grad_h, grad_b);
    curl.sample_tangent_field(point, math::Y_AXIS, p.noise_scale, offset, true,
                              scalar, curl_h, curl_b);
    const float length = std::hypot(grad_h, grad_b);
    HS_EXPECT_GT(length, 0.0f);
    const auto gradient = central_difference(
        [&](const math::Vector &q) {
          return simplex.sample_scalar(q, p.noise_scale, offset);
        },
        point, step);
    const float tolerance = STENCIL_TOLERANCE * length;
    HS_EXPECT_NEAR(grad_h, math::dot(gradient, math::Y_AXIS), tolerance);
    HS_EXPECT_NEAR(grad_b,
                   math::dot(gradient, math::cross(point, math::Y_AXIS)),
                   tolerance);
    lateral_points += std::fabs(grad_b) > tolerance;
    HS_EXPECT_NEAR(curl_h, -grad_b, 1e-5f * length);
    HS_EXPECT_NEAR(curl_b, grad_h, 1e-5f * length);
  }
  HS_EXPECT_GT(lateral_points, 0);
}

/** @brief Regrowing after animated noise yields the same first chain as a fresh simulation. */
inline void test_regrow_resets_noise_phase_mapping() {
  OwnedSim<TestSim> previous;
  OwnedSim<TestSim> fresh;

  BranchingParams p{};
  p.growth_mode = BranchGrowthMode::BURST;
  p.root_layout = BranchRootLayout::SINGLE;
  p.seeds = 1u;
  p.fork_depth = 0u;
  p.noise_speed = 15.0f;
  previous.sim->regrow(p);
  previous.sim->advance(24.0f);
  BranchingParams paused = p;
  paused.animate_noise = false;
  previous.sim->set_params(paused);
  previous.sim->advance(1.0f);
  HS_EXPECT_GT(previous.sim->noise_phase(), 0.0f);

  previous.sim->regrow(p);
  fresh.sim->regrow(p);
  const auto *actual = previous.sim->first_block();
  const auto *expected = fresh.sim->first_block();
  HS_EXPECT_TRUE(actual && expected);
  if (!actual || !expected)
    return;
  HS_EXPECT_EQ(actual->run_count, expected->run_count);
  if (actual->run_count != expected->run_count)
    return;

  uint32_t nodes_compared = 0u;
  for (uint8_t r = 0; r < expected->run_count; ++r) {
    const auto &er = fresh.sim->run_header(*expected, r);
    const auto &ar = previous.sim->run_header(*actual, r);
    HS_EXPECT_EQ(ar.node_count, er.node_count);
    for (uint8_t n = 0; n < std::min(ar.node_count, er.node_count); ++n) {
      const auto wanted = fresh.sim->read_plot_node(*expected, r, n);
      const auto got = previous.sim->read_plot_node(*actual, r, n);
      HS_EXPECT_EQ(got.oct_x, wanted.oct_x);
      HS_EXPECT_EQ(got.oct_y, wanted.oct_y);
      HS_EXPECT_EQ(got.hop_units, wanted.hop_units);
      HS_EXPECT_EQ(got.noise_and_end, wanted.noise_and_end);
      ++nodes_compared;
    }
  }
  HS_EXPECT_GT(nodes_compared, 1u);
}

/** @brief Steered chains agree closely between 16 fps and 32 fps simulation cadences. */
inline void test_steered_frame_rate_invariance() {
  BranchingParams p = branch_configs::TENDRILS_PARAMS;
  p.animate_noise = false;

  OwnedSim<TestSim> sim16(sizeof(TestSim) + 262144u, 16.0f);
  OwnedSim<TestSim> sim32(sizeof(TestSim) + 262144u, 32.0f);
  sim16.sim->regrow(p);
  sim32.sim->regrow(p);

  for (int i = 0; i < 48; ++i)
    sim16.sim->advance(1.0f);
  for (int i = 0; i < 96; ++i)
    sim32.sim->advance(1.0f);

  const BranchTip *tip16 = first_growing_tip(*sim16.sim);
  const BranchTip *tip32 = first_growing_tip(*sim32.sim);
  HS_EXPECT_TRUE(tip16 != nullptr && tip32 != nullptr);
  if (!tip16 || !tip32)
    return;
  const double arc_err = chord_angle_between(tip16->pos, tip32->pos);
  HS_EXPECT_LT(arc_err, 0.05f);
  HS_EXPECT_NEAR(tip16->arc_since_split, tip32->arc_since_split, 0.03f);
}

/** @brief Planned root paths before any growth or retirement.
 * @param layout Root placement.
 * @param motif Midpoint construction.
 * @return Node positions in chain order. */
inline std::vector<std::vector<math::Vector>>
planned_paths(BranchRootLayout layout, BranchMidpointMode motif) {
  BranchingParams p = branch_configs::CESARO_PARAMS;
  p.root_layout = layout;
  p.midpoint_mode = motif;
  p.seeds = 4;
  p.subdivisions = 3;
  p.fork_depth = 0;
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  sim.regrow(p);
  const uint32_t expected = layout == BranchRootLayout::CAGE ? 12u : p.seeds;
  HS_EXPECT_EQ(sim.stats().live_blocks, expected);
  std::vector<std::vector<math::Vector>> paths;
  for (const auto *b = sim.first_block(); b; b = sim.next_block(b)) {
    auto &path = paths.emplace_back();
    for (uint8_t r = 0; r < b->run_count; ++r) {
      const auto &run = sim.run_header(*b, r);
      for (uint8_t k = 0; k < run.node_count; ++k)
        path.push_back(sim.read_plot_node(*b, r, k).pos());
    }
    HS_EXPECT_GT(path.size(), 2u);
    if (path.size() <= 2u)
      return {};
  }
  HS_EXPECT_EQ(paths.size(), expected);
  return paths;
}

/** @brief Midpoint motifs produce distinct paths around a closed loop. */
inline void test_motifs_close_loop() {
  std::vector<std::vector<math::Vector>> samples;
  for (BranchMidpointMode motif :
       {BranchMidpointMode::LIGHTNING, BranchMidpointMode::DRAGON,
        BranchMidpointMode::LEVY, BranchMidpointMode::KOCH,
        BranchMidpointMode::FLOWSNAKE}) {
    HS_CONTEXT("motif", static_cast<int>(motif));
    const auto paths = planned_paths(BranchRootLayout::LOOP, motif);
    if (paths.empty())
      continue;
    for (size_t i = 0; i < paths.size(); ++i) {
      const auto &next = paths[(i + 1) % paths.size()];
      HS_EXPECT_VEC(paths[i].back(), next.front(), 1e-4f);
      HS_EXPECT_GT((paths[i].front() - next.front()).length(), 1.0f);
    }
    const auto &path = paths.front();
    for (const auto &other : samples) {
      HS_EXPECT_FALSE(
          std::equal(path.begin(), path.end(), other.begin(), other.end(),
                     [](const math::Vector &a, const math::Vector &b) {
                       return approx_vec(a, b, 1e-4f);
                     }));
    }
    samples.push_back(path);
  }
}

/** @brief Dragon alternates fold directions while Levy keeps both positive. */
inline void test_midpoint_fold_directions() {
  for (auto motif : {BranchMidpointMode::DRAGON, BranchMidpointMode::LEVY}) {
    HS_CONTEXT("motif", static_cast<int>(motif));
    BranchingParams p{.growth_mode = BranchGrowthMode::BURST,
                      .seeds = 1,
                      .span_arc = 0.2f,
                      .angle_jitter = 0.0f,
                      .interval_jitter = 0.0f,
                      .midpoint_mode = motif,
                      .subdivisions = 2,
                      .fork_depth = 0,
                      .steering_mode = BranchSteeringMode::ALIGN,
                      .noise_strength = 0.0f,
                      .smoothing = 1.0f};
    OwnedSim<TestSim> owned;
    auto &sim = *owned.sim;
    sim.regrow(p);
    const auto *block = sim.first_block();
    HS_EXPECT_TRUE(block != nullptr);
    if (!block)
      return;
    const auto count = sim.run_header(*block, 0).node_count;
    HS_EXPECT_EQ(count, 5u);
    if (count != 5)
      return;
    const auto node = [&](int i) {
      return sim.read_plot_node(*block, 0, i).pos();
    };
    const auto fold = [&](int i) {
      return math::dot(node(i), math::cross(node(i - 1), node(i + 1)));
    };
    HS_EXPECT_GT(fold(1), 0.0f);
    if (motif == BranchMidpointMode::DRAGON)
      HS_EXPECT_LT(fold(3), 0.0f);
    else
      HS_EXPECT_GT(fold(3), 0.0f);
  }
}

/** @brief Very short arcs interpolate toward the supplied endpoint. */
inline void test_short_arc_interpolation() {
  const math::Vector end = math::Vector(1.0f, 3e-5f, 4e-5f).normalized();
  const float arc = Animation::detail::unit_arc(math::X_AXIS, end);
  HS_EXPECT_NEAR(arc, 5e-5f, 1e-9f);
  const auto midpoint =
      Animation::detail::slerp_unit(math::X_AXIS, end, arc, 0.5f);
  HS_EXPECT_VEC(midpoint, (math::X_AXIS + end).normalized(), 1e-7f);
}

/** @brief Scan simplification requires a short arc and on-time midpoint. */
inline void test_short_scan_span() {
  using Animation::detail::ScanSpanPoint;
  const ScanSpanPoint start{math::X_AXIS, 0u};
  const ScanSpanPoint end{math::Vector(1.0f, 0.0002f, 0.0f).normalized(), 512u};
  const auto point_at = [](uint8_t) {
    return ScanSpanPoint{math::Vector(1.0f, 0.0001f, 0.0f).normalized(), 256u};
  };
  HS_EXPECT_TRUE(Animation::detail::scan_span_within_tol<288>(start, end, 1u,
                                                              2u, point_at));

  const auto accepts = [&](float arc, uint32_t birth_q8) {
    const ScanSpanPoint stop{{cosf(arc), sinf(arc), 0.0f}, 512u};
    const ScanSpanPoint middle{(start.pos + stop.pos).normalized(), birth_q8};
    return Animation::detail::scan_span_within_tol<288>(
        start, stop, 1u, 2u, [&](uint8_t) { return middle; });
  };
  HS_EXPECT_TRUE(accepts(0.1f, 256u));
  HS_EXPECT_FALSE(accepts(0.1f, 384u));
  HS_EXPECT_FALSE(
      accepts(Animation::BRANCH_SCAN_SIMPLIFY_MAX_ARC + 0.1f, 256u));
}

/** @brief Root placements match their spherical layouts. */
inline void test_root_layouts() {
  constexpr float TOL = 2e-4f;
  for (BranchRootLayout layout :
       {BranchRootLayout::SCATTER, BranchRootLayout::SINGLE,
        BranchRootLayout::BIPOLAR, BranchRootLayout::EQUATOR,
        BranchRootLayout::SYMMETRIC, BranchRootLayout::CAGE}) {
    HS_CONTEXT("layout", static_cast<int>(layout));
    const auto paths = planned_paths(layout, BranchMidpointMode::KOCH);
    for (size_t i = 0; i < paths.size(); ++i) {
      const auto &start = paths[i].front();
      if (layout == BranchRootLayout::SINGLE ||
          layout == BranchRootLayout::BIPOLAR) {
        const float pole =
            layout == BranchRootLayout::BIPOLAR && i % 2 ? -1.0f : 1.0f;
        HS_EXPECT_VEC(start, math::Y_AXIS * pole, TOL);
      } else if (layout == BranchRootLayout::CAGE) {
        const auto &end = paths[i].back();
        for (const auto &v : {start, end})
          HS_EXPECT_NEAR(std::abs(v.x) + std::abs(v.y) + std::abs(v.z), 1.0f,
                         TOL);
        HS_EXPECT_NEAR(math::dot(start, end), 0.0f, TOL);
        for (size_t j = 0; j < i; ++j) {
          const auto &a = paths[j].front();
          const auto &b = paths[j].back();
          HS_EXPECT_FALSE(approx_vec(start, a, TOL) && approx_vec(end, b, TOL));
          HS_EXPECT_FALSE(approx_vec(start, b, TOL) && approx_vec(end, a, TOL));
        }
      } else {
        if (layout == BranchRootLayout::EQUATOR)
          HS_EXPECT_NEAR(start.y, 0.0f, TOL);
        if (layout == BranchRootLayout::SYMMETRIC) {
          const float fraction =
              (static_cast<float>(i) + 0.5f) / static_cast<float>(paths.size());
          HS_EXPECT_NEAR(start.y, 1.0f - 2.0f * fraction, TOL);
          if (i == 1)
            HS_EXPECT_GT(start.z, 0.0f);
        }
        for (size_t j = 0; j < i; ++j)
          HS_EXPECT_FALSE(approx_vec(start, paths[j].front(), TOL));
      }
    }
  }
}

/** @brief Positive tropism bends equatorial roots farther north than negative tropism. */
inline void test_tropism_direction() {
  for (const int subdivisions : {0, 2}) {
    HS_CONTEXT("subdivisions", subdivisions);
    const auto end_heights = [&](float tropism) {
      BranchingParams p{};
      p.growth_mode = BranchGrowthMode::BURST;
      p.root_layout = BranchRootLayout::EQUATOR;
      p.noise_type = BranchNoiseType::NONE;
      p.subdivisions = subdivisions;
      p.fork_depth = 0;
      p.interval_jitter = 0.0f;
      p.jaggedness = 0.0f;
      p.span_arc = 1.0f;
      p.tropism = tropism;
      OwnedSim<TestSim> owned;
      auto &sim = *owned.sim;
      sim.regrow(p);
      sim.advance(16.0f);
      std::vector<float> heights;
      for (const auto *b = sim.first_block(); b; b = sim.next_block(b)) {
        for (uint8_t r = b->run_count; r > 0; --r) {
          const auto count = sim.run_header(*b, r - 1).node_count;
          if (count != 0) {
            heights.push_back(sim.read_plot_node(*b, r - 1, count - 1).pos().y);
            break;
          }
        }
      }
      HS_EXPECT_EQ(heights.size(), p.seeds);
      return heights;
    };
    const auto north = end_heights(1.0f);
    const auto south = end_heights(-1.0f);
    HS_EXPECT_SIZE_OR_RETURN(north, south.size());
    for (size_t i = 0; i < north.size(); ++i)
      HS_EXPECT_GT(north[i], south[i]);
  }
}

/** @brief Noise turns a growing tip toward the side its sampled driver points to. */
inline void test_noise_steering_direction() {
  struct Case {
    BranchNoiseType noise;
    BranchSteeringMode steering;
  };
  for (const auto [noise, steering] :
       {Case{BranchNoiseType::SIMPLEX, BranchSteeringMode::ALIGN},
        Case{BranchNoiseType::CURL, BranchSteeringMode::DEFLECT},
        Case{BranchNoiseType::SIMPLEX, BranchSteeringMode::DEFLECT}}) {
    HS_CONTEXT("noise type", static_cast<int>(noise));
    HS_CONTEXT("steering", static_cast<int>(steering));
    const bool needs_flow =
        steering == BranchSteeringMode::ALIGN || noise == BranchNoiseType::CURL;
    int left = 0, right = 0;
    for (uint32_t seed = 1u; seed <= 12u; ++seed) {
      HS_CONTEXT("seed", static_cast<int>(seed));
      BranchingParams p{};
      p.growth_mode = BranchGrowthMode::BURST;
      p.root_layout = BranchRootLayout::SINGLE;
      p.seeds = 1;
      p.subdivisions = 0;
      p.fork_depth = 0;
      p.interval_jitter = 0.0f;
      p.span_arc = 1.0f;
      p.growth_speed = 0.1f;
      p.spiral = 0.0f;
      p.tropism = 0.0f;
      p.noise_type = noise;
      p.steering_mode = steering;
      p.animate_noise = false;
      p.seed = seed;

      math::Vector start, offset;
      const auto first_hop = [&](float strength) {
        p.noise_strength = strength;
        OwnedSim<TestSim> owned;
        auto &sim = *owned.sim;
        sim.regrow(p);
        const auto &tip = sim.tip_pool()[0];
        HS_EXPECT_EQ(tip.hop_count, 1u);
        start = sim.read_plot_node(*sim.first_block(), 0, 0).pos();
        offset = math::noise_sphere_loop_offset(sim.noise_phase());
        return tip.pos;
      };
      const auto straight = first_hop(0.0f);
      const auto steered = first_hop(1.0f);
      const auto heading =
          (straight - start * math::dot(straight, start)).normalized();

      BranchNoiseField field;
      field.configure(p);
      float scalar, flow_h, flow_b;
      field.sample_tangent_field(start, heading, p.noise_scale, offset,
                                 needs_flow, scalar, flow_h, flow_b);
      const float driver = needs_flow ? flow_b : scalar;
      if (std::fabs(driver) < 0.1f)
        continue;
      const float lateral =
          math::dot(steered - straight, math::cross(start, heading));
      HS_EXPECT_GT(lateral * std::copysign(1.0f, driver), 1e-6f);
      ++(driver > 0.0f ? left : right);
    }
    HS_EXPECT_GT(left, 0);
    HS_EXPECT_GT(right, 0);
  }
}

/** @brief Noise displaces a span's midpoint toward the side its sampled driver
 *         points to. */
inline void test_noise_midpoint_displacement() {
  struct Case {
    BranchNoiseType noise;
    BranchSteeringMode steering;
  };
  for (const auto [noise, steering] :
       {Case{BranchNoiseType::RIDGED, BranchSteeringMode::MODULATED},
        Case{BranchNoiseType::CURL, BranchSteeringMode::MODULATED},
        Case{BranchNoiseType::SIMPLEX, BranchSteeringMode::ALIGN}}) {
    HS_CONTEXT("noise type", static_cast<int>(noise));
    HS_CONTEXT("steering", static_cast<int>(steering));
    const bool needs_flow =
        steering == BranchSteeringMode::ALIGN || noise == BranchNoiseType::CURL;
    int left = 0, right = 0;
    for (uint32_t seed = 1u; seed <= 4u; ++seed) {
      HS_CONTEXT("seed", static_cast<int>(seed));
      BranchingParams p{};
      p.growth_mode = BranchGrowthMode::BURST;
      p.root_layout = BranchRootLayout::CAGE;
      p.subdivisions = 1;
      p.fork_depth = 0;
      p.interval_jitter = 0.0f;
      p.animate_noise = false;
      p.noise_type = noise;
      p.steering_mode = steering;
      p.seed = seed;

      struct Span {
        math::Vector start, mid, end;
      };
      math::Vector offset;
      const auto spans = [&](float strength) {
        p.noise_strength = strength;
        OwnedSim<TestSim> owned;
        auto &sim = *owned.sim;
        sim.regrow(p);
        offset = math::noise_sphere_loop_offset(sim.noise_phase());
        std::vector<Span> result;
        for (const auto *b = sim.first_block(); b; b = sim.next_block(b)) {
          const uint8_t last = sim.run_header(*b, 0).node_count - 1u;
          const Span span{sim.read_plot_node(*b, 0, 0).pos(),
                          sim.read_plot_node(*b, 0, last / 2u).pos(),
                          sim.read_plot_node(*b, 0, last).pos()};
          // Both halves of a bisected span hold equal hop counts.
          HS_EXPECT_NEAR(math::dot(span.mid, span.start - span.end), 0.0f,
                         2e-4f);
          result.push_back(span);
        }
        return result;
      };
      const auto still = spans(0.0f);
      const auto driven = spans(1.0f);
      HS_EXPECT_EQ(still.size(), 12u);
      HS_EXPECT_EQ(driven.size(), still.size());
      if (driven.size() != still.size())
        return;

      BranchNoiseField field;
      field.configure(p);
      for (size_t i = 0; i < still.size(); ++i) {
        HS_CONTEXT("edge", static_cast<int>(i));
        const auto &[start, still_mid, end] = still[i];
        const auto mid = (start + end).normalized();
        const auto normal = math::cross(start, end).normalized();
        float scalar, flow_h, flow_b;
        field.sample_tangent_field(mid, math::cross(normal, mid), p.noise_scale,
                                   offset, needs_flow, scalar, flow_h, flow_b);
        const float driver = needs_flow ? flow_b : scalar;
        if (std::fabs(driver) < 0.1f)
          continue;
        const float shift = math::dot(driven[i].mid - still_mid, normal);
        HS_EXPECT_GT(shift * std::copysign(1.0f, driver), 1e-3f);
        ++(driver > 0.0f ? left : right);
      }
    }
    HS_EXPECT_GT(left, 0);
    HS_EXPECT_GT(right, 0);
  }
}

/** @brief Modulated steering scales midpoint fork chance by field magnitude. */
inline void test_modulated_fork_chance() {
  const auto forks = [](BranchSteeringMode steering, BranchNoiseType noise) {
    std::vector<bool> result;
    for (uint32_t seed = 1u; seed <= 8u; ++seed) {
      BranchingParams p{};
      p.growth_mode = BranchGrowthMode::BURST;
      p.root_layout = BranchRootLayout::CAGE;
      p.subdivisions = 1;
      p.fork_depth = 1;
      p.midpoint_fork = 0.6f;
      p.interval_jitter = 0.0f;
      p.animate_noise = false;
      p.noise_type = noise;
      p.steering_mode = steering;
      p.seed = seed;
      OwnedSim<TestSim> owned;
      auto &sim = *owned.sim;
      sim.regrow(p);
      for (const auto *b = sim.first_block(); b; b = sim.next_block(b))
        result.push_back(b->run_count > 1u);
    }
    HS_EXPECT_EQ(result.size(), 8u * 12u);
    return result;
  };
  const auto expect_strict_subset = [](const std::vector<bool> &subset,
                                       const std::vector<bool> &superset) {
    HS_EXPECT_EQ(subset.size(), superset.size());
    if (subset.size() != superset.size())
      return;
    int shared = 0, extra = 0;
    for (size_t i = 0; i < subset.size(); ++i) {
      HS_EXPECT_TRUE(!subset[i] || superset[i]);
      shared += subset[i];
      extra += superset[i] && !subset[i];
    }
    HS_EXPECT_GT(shared, 0);
    HS_EXPECT_GT(extra, 0);
  };
  const auto quiet =
      forks(BranchSteeringMode::MODULATED, BranchNoiseType::NONE);
  expect_strict_subset(
      quiet, forks(BranchSteeringMode::DEFLECT, BranchNoiseType::NONE));
  expect_strict_subset(
      quiet, forks(BranchSteeringMode::MODULATED, BranchNoiseType::RIDGED));
}

/** @brief Fade curves decrease continuously from full alpha to zero. */
inline void test_branch_fade_curves() {
  for (auto curve : {BranchFadeCurve::SMOOTH, BranchFadeCurve::LINEAR,
                     BranchFadeCurve::AFTERGLOW, BranchFadeCurve::CRISP}) {
    HS_CONTEXT("curve", static_cast<int>(curve));
    HS_EXPECT_EQ(TestSim::fade_alpha(curve, -0.1f), 0.0f);
    float previous = TestSim::fade_alpha(curve, 0.0f);
    HS_EXPECT_EQ(previous, 1.0f);
    for (int i = 1; i <= 256; ++i) {
      HS_CONTEXT("step", i);
      const float alpha = TestSim::fade_alpha(curve, i / 256.0f);
      HS_EXPECT_GE(alpha, 0.0f);
      HS_EXPECT_LE(alpha, 1.0f);
      HS_EXPECT_LE(alpha, previous + 1e-6f);
      HS_EXPECT_LE(previous - alpha, 0.02f);
      previous = alpha;
    }
    HS_EXPECT_EQ(previous, 0.0f);
  }
}

/** @brief Capped branch fades keep BURST respawn near the last run's death. */
inline void test_burst_respawn_uses_packed_fade_limit() {
  for (int rate : {60, 100000}) {
    HS_CONTEXT("fps", rate);
    const float fps = static_cast<float>(rate);
    OwnedSim<TestSim> owned(sizeof(TestSim) + 262144u, fps);
    auto &sim = *owned.sim;
    BranchingParams p{};
    p.growth_mode = BranchGrowthMode::BURST;
    p.root_layout = BranchRootLayout::SINGLE;
    p.seeds = 1;
    p.subdivisions = 1;
    p.fork_depth = 0;
    p.midpoint_fork = 0.0f;
    p.span_arc = 0.12f;
    p.interval_jitter = 0.0f;
    p.growth_speed = 16.0f;
    p.fade_seconds = 100.0f;
    sim.regrow(p);

    const auto *first = sim.first_block();
    HS_EXPECT_TRUE(first != nullptr && first->run_count == 1);
    if (!first || first->run_count != 1)
      continue;
    const auto &run = sim.run_header(*first, 0);
    HS_EXPECT_GT(run.node_count, 0u);
    if (run.node_count == 0u)
      continue;
    std::array<uint32_t, Animation::BRANCH_PLOT_RUN_NODES> births{};
    sim.decode_run_births(*first, 0, births.data());
    const uint32_t last_birth = births[run.node_count - 1u];
    const uint32_t life = sim.run_life_q8(*first, run.generation());
    const float stored_seconds =
        static_cast<float>(life) / (fps * BRANCH_TIME_SCALE);
    HS_EXPECT_NEAR(sim.active_params().fade_seconds, stored_seconds,
                   1.0f / (16.0f * fps));
    HS_EXPECT_LT(stored_seconds, p.fade_seconds);

    const uint32_t death = last_birth + life;
    const uint32_t tolerance = static_cast<uint32_t>(
        std::ceil(life * (1.0 - BRANCH_BURST_WAIT_FRACTION)));
    uint32_t respawn = 0;
    while (sim.frame_end_q8() <= death + tolerance && respawn == 0u) {
      sim.advance(1.0f);
      for (const auto *block = sim.first_block(); block;
           block = sim.next_block(block))
        if (block->base_time != 0u) {
          respawn = block->base_time;
          break;
        }
    }
    HS_EXPECT_GE(respawn, death - tolerance);
    HS_EXPECT_LE(respawn, death + tolerance);
  }
}

/** @brief BURST starts the next wave just before the last fork fades. */
inline void test_burst_respawn_tracks_fork_fade() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  BranchingParams p{.growth_mode = BranchGrowthMode::BURST,
                    .root_layout = BranchRootLayout::SINGLE,
                    .seeds = 1u,
                    .max_depth = 2u,
                    .span_arc = 1.0f,
                    .interval_jitter = 0.0f,
                    .termination_chance = 0.0f,
                    .subdivisions = 1u,
                    .fork_depth = 0u,
                    .growth_speed = 1.0f,
                    .fade_seconds = 0.75f,
                    .fork_ttl = 0.5f};
  sim.regrow(p);
  for (int frame = 0; frame < 64 && sim.stats().active_tips; ++frame)
    sim.advance(1.0f);
  HS_EXPECT_EQ(sim.stats().active_tips, 0u);
  const uint32_t idle = sim.frame_end_q8();
  uint32_t death = 0;
  for (const auto *b = sim.first_block(); b; b = sim.next_block(b)) {
    if (!b->is_live())
      continue;
    const auto &run = sim.run_header(*b, 0);
    if (run.generation() != 1u || run.node_count == 0u)
      continue;
    std::array<uint32_t, Animation::BRANCH_PLOT_RUN_NODES> births{};
    sim.decode_run_births(*b, 0, births.data());
    death = std::max(death, births[run.node_count - 1u] +
                                sim.run_life_q8(*b, run.generation()));
  }
  HS_EXPECT_GT(death, idle);
  while (sim.frame_end_q8() < death)
    sim.advance(1.0f);
  uint32_t respawn = 0;
  for (const auto *b = sim.first_block(); b; b = sim.next_block(b))
    if (b->base_time >= idle)
      respawn = b->base_time;
  HS_EXPECT_NEAR(respawn, idle + BRANCH_BURST_WAIT_FRACTION * (death - idle),
                 1.0);
}

/** @brief Initialization caps preconfigured BURST timing before the first advance. */
inline void test_branch_init_caps_active_fade() {
  std::vector<uint8_t> backing(sizeof(TestSim) + 262144u);
  Arena arena(backing.data(), backing.size());
  TestSim sim;
  BranchingParams p{};
  p.growth_mode = BranchGrowthMode::BURST;
  p.root_layout = BranchRootLayout::SINGLE;
  p.seeds = 1;
  p.subdivisions = 0;
  p.fork_depth = 0;
  p.fade_seconds = 100.0f;
  sim.set_params(p);
  sim.init(arena, 100000.0f);

  constexpr float PACKED_FRAME_RANGE =
      (static_cast<float>(std::numeric_limits<uint16_t>::max()) + 1.0f) / 16.0f;
  HS_EXPECT_LT(sim.active_params().fade_seconds * sim.frames_per_second(),
               PACKED_FRAME_RANGE);
  HS_EXPECT_EQ(sim.active_params().growth_mode, BranchGrowthMode::BURST);
  sim.advance(PACKED_FRAME_RANGE);
  HS_EXPECT_GT(sim.stats().live_blocks, 0u);
}

/** @brief Burst mode retires the first wave and spawns another. */
inline void test_burst_wave_retirement() {
  OwnedSim<TestSim> burst;
  BranchingParams bp = branch_configs::CESARO_PARAMS;
  bp.growth_mode = BranchGrowthMode::BURST;
  bp.fade_seconds = 0.6f;
  bp.growth_speed = 3.0f;
  bp.subdivisions = 2;
  bp.fork_depth = 1;
  burst.sim->regrow(bp);
  const uint32_t wave1_blocks = burst.sim->stats().live_blocks;
  HS_EXPECT_GT(wave1_blocks, 0u);

  for (int f = 0; f < 64; ++f)
    burst.sim->advance(1.0f);
  burst.sim->compact_now();
  const BranchBlockHeader *first = burst.sim->first_block();
  HS_EXPECT_TRUE(first != nullptr);
  if (!first)
    return;
  HS_EXPECT_GT(first->base_time, 0u);
  HS_EXPECT_GT(burst.sim->stats().live_blocks, 0u);
}

/** @brief Relay mode sustains live runs across waves. */
inline void test_relay_liveness() {
  OwnedSim<TestSim> relay;
  BranchingParams rp = branch_configs::RELAY_PARAMS;
  rp.growth_mode = BranchGrowthMode::RELAY;
  rp.fade_seconds = 1.0f;
  relay.sim->regrow(rp);
  for (int f = 0; f < 64; ++f)
    relay.sim->advance(1.0f);
  HS_EXPECT_GT(relay.sim->stats().live_runs, 0u);
}

/** @brief Rebasing preserves live block ages and growing tip clocks. */
inline void test_clock_rebase() {
  OwnedSim<TestSim> rb;
  auto &sim = *rb.sim;
  BranchingParams rebase_params{};
  rebase_params.growth_mode = BranchGrowthMode::BURST;
  rebase_params.seeds = 1;
  rebase_params.max_depth = 1;
  rebase_params.subdivisions = 0;
  rebase_params.fork_depth = 0;
  rebase_params.noise_type = BranchNoiseType::NONE;
  rebase_params.span_arc = 1.0f;
  rebase_params.growth_speed = 0.3f;
  rebase_params.fade_seconds = 1.5f;
  sim.regrow(rebase_params);
  constexpr float CROSSING_FRAMES = 8.0f;
  const float near_threshold =
      static_cast<float>(BRANCH_REBASE_THRESHOLD / BRANCH_TIME_SCALE) - 4.0f;
  sim.advance(near_threshold);
  sim.advance(1.0f);
  sim.commit_structural(rebase_params);
  const uint32_t before = sim.frame_end_q8();
  HS_EXPECT_LT(before, BRANCH_REBASE_THRESHOLD);
  struct BlockClock {
    uint16_t slot;
    uint8_t generation;
    uint32_t age;
  };
  std::vector<BlockClock> clocks;
  for (const auto *block = sim.first_block(); block;
       block = sim.next_block(block)) {
    if (block->retired_count < block->run_count)
      clocks.push_back({block->slot, sim.handle(block->slot).generation,
                        before - block->base_time});
  }
  sim.advance(CROSSING_FRAMES);
  const uint32_t after = sim.frame_end_q8();
  const uint32_t delta = CROSSING_FRAMES * BRANCH_TIME_SCALE;
  HS_EXPECT_EQ(after, before + delta - Animation::BRANCH_REBASE_STEP);
  int survivors = 0;
  for (const auto &clock : clocks) {
    const auto *block = sim.block_by_slot(clock.slot, clock.generation);
    if (!block || block->retired_count == block->run_count)
      continue;
    ++survivors;
    HS_EXPECT_LE(block->base_time, after);
    HS_EXPECT_EQ(after - block->base_time, clock.age + delta);
  }
  HS_EXPECT_GT(survivors, 0);
  int growing_tips = 0;
  for (const auto &tip : sim.tip_pool()) {
    if (!tip.active() || !tip.growing())
      continue;
    ++growing_tips;
    HS_EXPECT_LT(std::abs(int64_t(tip.path_time_q8) - after),
                 int64_t{1024} * BRANCH_TIME_SCALE);
  }
  HS_EXPECT_GT(growing_tips, 0);

  sim.regrow(rebase_params);
  sim.advance(near_threshold);
  sim.advance(1.0f);
  rebase_params.subdivisions = 2;
  rebase_params.interval_jitter = 0.0f;
  rebase_params.jaggedness = 0.0f;
  sim.commit_structural(rebase_params);
  const uint32_t root_time = sim.frame_end_q8() - Animation::BRANCH_REBASE_STEP;
  sim.advance(CROSSING_FRAMES);
  HS_EXPECT_EQ(sim.frame_end_q8(), root_time + delta);
  const BranchTip *root = first_growing_tip(sim);
  HS_EXPECT_TRUE(root != nullptr);
  if (!root)
    return;
  const uint16_t root_slot = root->block_slot;
  HS_EXPECT_NE(root_slot, BRANCH_NO_SLOT);
  for (int i = 0; i < 56; ++i)
    sim.advance(1.0f);
  for (const auto &tip : sim.tip_pool())
    if (tip.active() && tip.growing())
      HS_EXPECT_NE(tip.block_slot, root_slot);
  for (int i = 0; i < 32; ++i)
    sim.advance(1.0f);
  bool respawned = false;
  for (const auto *block = sim.first_block(); block;
       block = sim.next_block(block))
    respawned |= block->base_time > root_time;
  HS_EXPECT_TRUE(respawned);
}

/** @brief Idle refills in CONTINUOUS mode leave the periodic spawn timer alone. */
inline void test_continuous_refill_keeps_spawn_period() {
  constexpr uint32_t PERIOD_Q8 = 640u;
  constexpr int FRAMES = 40;
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  BranchingParams p{};
  p.growth_mode = BranchGrowthMode::CONTINUOUS;
  p.root_layout = BranchRootLayout::SINGLE;
  p.seeds = 1u;
  p.max_depth = 1u;
  p.subdivisions = 0u;
  p.fork_depth = 0u;
  p.interval_jitter = 0.0f;
  p.span_arc = 0.05f;
  p.growth_speed = 3.0f;
  p.fade_seconds = 0.5f;
  p.noise_type = BranchNoiseType::NONE;
  p.spawn_rate = sim.frames_per_second() * BRANCH_TIME_SCALE /
                 static_cast<float>(PERIOD_Q8);
  sim.regrow(p);

  std::vector<uint32_t> births;
  for (int frame = 0; frame < FRAMES; ++frame) {
    sim.advance(1.0f);
    for (const auto *block = sim.first_block(); block;
         block = sim.next_block(block))
      births.push_back(block->base_time);
  }
  HS_EXPECT_EQ(sim.stats().dropped_spawns, 0u);
  HS_EXPECT_EQ(sim.stats().dropped_events, 0u);
  int refills = 0;
  for (const uint32_t birth : births) {
    if (birth % PERIOD_Q8 == 0u)
      continue;
    HS_EXPECT_EQ(birth % BRANCH_TIME_SCALE, 0u);
    ++refills;
  }
  HS_EXPECT_GT(refills, 0);
  for (uint32_t due = PERIOD_Q8; due <= sim.frame_end_q8(); due += PERIOD_Q8)
    HS_EXPECT_TRUE(std::find(births.begin(), births.end(), due) !=
                   births.end());
}

/** @brief Growing steered tips retain their run while every node is past its fade. */
inline void test_growing_tip_keeps_run_during_fade_gap() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  BranchingParams p{};
  p.growth_mode = BranchGrowthMode::BURST;
  p.root_layout = BranchRootLayout::SCATTER;
  p.seeds = 1u;
  p.subdivisions = 0u;
  p.fork_depth = 0u;
  p.stroke = BranchStroke::SCAN;
  p.growth_speed = 0.055f;
  p.fade_seconds = 0.05f;
  sim.regrow(p);

  const auto *initial = sim.first_block();
  HS_EXPECT_TRUE(initial);
  if (!initial)
    return;
  const uint16_t slot = initial->slot;
  const uint8_t generation = sim.handle(slot).generation;
  HS_EXPECT_GT(initial->run_count, 1u);

  bool observed_gap = false;
  for (int frame = 0; frame < 128; ++frame) {
    sim.advance(1.0f / 16.0f);
    const auto *block = sim.block_by_slot(slot, generation);
    HS_EXPECT_TRUE(block && block->is_growing());
    if (!block || !block->is_growing())
      return;
    bool found_tip = false;
    for (const BranchTip &tip : sim.tip_pool()) {
      if (!tip.active() || !tip.growing() || tip.block_slot != slot)
        continue;
      found_tip = true;
      const BranchRunHeader &run = sim.run_header(*block, tip.run_index);
      std::array<uint32_t, BRANCH_DEFAULT_SCAN_RUN> births{};
      sim.decode_run_births(*block, tip.run_index, births.data());
      const auto first_future = std::upper_bound(
          births.begin(), births.begin() + run.node_count, sim.frame_end_q8());
      if (first_future != births.begin()) {
        const uint32_t death =
            *(first_future - 1) + sim.run_life_q8(*block, run.generation());
        observed_gap |= death < sim.frame_start_q8() &&
                        sim.frame_end_q8() < tip.path_time_q8;
      }
    }
    HS_EXPECT_TRUE(found_tip);
  }
  HS_EXPECT_TRUE(observed_gap);
}

/** @brief Structural edits preserve planned births through the last frame. */
inline void test_structural_commit_preserves_planned_births() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  for (auto stroke : {BranchStroke::PLOT, BranchStroke::SCAN}) {
    auto params = ForkFestFixture::STORM_PARAMS;
    params.seeds = 1;
    params.stroke = stroke;
    sim.regrow(params);
    sim.advance(3.0f);
    const auto *first = sim.first_block();
    HS_EXPECT_TRUE(first && !first->is_steered());
    if (!first)
      return;
    const auto slot = first->slot;
    const auto generation = sim.handle(slot).generation;
    const auto cutoff = sim.frame_end_q8();
    const auto visible_births = [&](const BranchBlockHeader &block) {
      std::vector<std::vector<uint32_t>> visible(block.run_count);
      size_t count = 0;
      for (uint8_t r = block.retired_count; r < block.run_count; ++r) {
        const auto &run = sim.run_header(block, r);
        if (run.is_dead())
          continue;
        auto &births = visible[r];
        births.resize(run.node_count);
        sim.decode_run_births(block, r, births.data());
        births.erase(std::upper_bound(births.begin(), births.end(), cutoff),
                     births.end());
        count += births.size();
      }
      HS_EXPECT_GT(count, 2u);
      return visible;
    };
    const auto before = visible_births(*first);

    params.subdivisions = 0;
    sim.commit_structural(params);
    const auto *old = sim.block_by_slot(slot, generation);
    HS_EXPECT_TRUE(old);
    if (!old)
      return;
    HS_EXPECT_TRUE(visible_births(*old) == before);
    const auto *root = sim.next_block(old);
    HS_EXPECT_TRUE(root && root->is_steered() && root->base_time == cutoff);
  }
}

/** @brief Structural commit truncates active chains, preserves fading prefix, and reclaims slack. */
inline void test_structural_commit_and_steered_reclaim() {
  OwnedSim<TestSim> fixture;
  TestSim &sim = *fixture.sim;
  BranchingParams sp = branch_configs::TENDRILS_PARAMS;
  sp.seeds = 4;
  sp.span_arc = 2.4f;
  sp.stroke = BranchStroke::SCAN;
  sp.fade_curve = BranchFadeCurve::SMOOTH;
  sp.fade_seconds = 2.0f;
  sim.regrow(sp);
  sim.advance(2.0f);

  const BranchBlockHeader *first = sim.first_block();
  const bool has_reservation =
      first && first->is_scan() && first->is_steered() && first->is_growing() &&
      first->retired_count == 0u && first->run_count > 1u;
  HS_EXPECT_TRUE(has_reservation);
  if (!has_reservation)
    return;
  const auto &tail = sim.run_header(*first, first->run_count - 1u);
  HS_EXPECT_TRUE(tail.is_dead() && tail.node_count == 0u);
  const uint8_t count = sim.run_header(*first, 0u).node_count;
  HS_EXPECT_GT(count, uint8_t{1});
  const uint16_t slot = first->slot;
  const uint8_t generation = sim.handle(slot).generation;
  const uint8_t cap = sim.scan_group_record(*first, 0u).joined_cap;
  std::vector<uint32_t> before_births(count);
  std::vector<BranchPlotNode> before_nodes;
  sim.decode_run_births(*first, 0u, before_births.data());
  for (uint8_t i = 0; i < count; ++i)
    before_nodes.push_back(sim.read_plot_node(*first, 0u, i));
  const auto check_survivor = [&]() {
    const auto *block = sim.block_by_slot(slot, generation);
    HS_EXPECT_TRUE(block && block->is_scan());
    if (!block || !block->is_scan())
      return;
    HS_EXPECT_EQ(block->fade_curve(), BranchFadeCurve::SMOOTH);
    HS_EXPECT_FALSE(block->is_growing());
    const bool has_run = block->retired_count == 0u && block->run_count > 0u;
    HS_EXPECT_TRUE(has_run);
    if (!has_run)
      return;
    const uint8_t after_count = sim.run_header(*block, 0u).node_count;
    const uint8_t after_cap = sim.scan_group_record(*block, 0u).joined_cap;
    HS_EXPECT_EQ(after_count, count);
    HS_EXPECT_EQ(after_cap, cap);
    if (after_count != count || after_cap != cap)
      return;
    std::vector<uint32_t> after_births(count);
    sim.decode_run_births(*block, 0u, after_births.data());
    for (uint8_t i = 0; i < count; ++i) {
      const auto node = sim.read_plot_node(*block, 0u, i);
      HS_EXPECT_EQ(node.oct_x, before_nodes[i].oct_x);
      HS_EXPECT_EQ(node.oct_y, before_nodes[i].oct_y);
      HS_EXPECT_EQ(after_births[i], before_births[i]);
    }
  };

  BranchingParams tiny = sp;
  tiny.seeds = 1;
  tiny.span_arc = 0.05f;
  tiny.subdivisions = 1;
  tiny.fork_depth = 0;
  tiny.stroke = BranchStroke::PLOT;
  tiny.fade_curve = BranchFadeCurve::CRISP;
  sim.commit_structural(tiny);
  {
    HS_CONTEXT("after structural commit");
    check_survivor();
  }
  const size_t before_compact = sim.pool_bytes_used();
  sim.compact_now();
  HS_EXPECT_LT(sim.pool_bytes_used(), before_compact);
  {
    HS_CONTEXT("after compaction");
    check_survivor();
  }
  bool new_root = false;
  for (const auto *block = sim.first_block(); block;
       block = sim.next_block(block))
    new_root |= block->is_live() && !block->is_scan() &&
                block->fade_curve() == BranchFadeCurve::CRISP;
  HS_EXPECT_TRUE(new_root);
}

/** @brief A smaller burst spawns after a full pool reclaims fading runs. */
inline void test_overflow_drop_and_recovery() {
  using TinySim = BranchGrowth<144, 4096, 16, 16, 64>;
  OwnedSim<TinySim> tiny(sizeof(TinySim) + 65536u, 16.0f);
  auto &sim = *tiny.sim;
  BranchingParams p{.growth_mode = BranchGrowthMode::BURST,
                    .root_layout = BranchRootLayout::SINGLE,
                    .seeds = 16u,
                    .max_depth = 1u,
                    .span_arc = 1.6f,
                    .interval_jitter = 0.0f,
                    .subdivisions = 5u,
                    .fork_depth = 0u,
                    .jaggedness = 0.0f,
                    .midpoint_fork = 0.0f,
                    .growth_speed = 4.0f,
                    .fade_seconds = 0.35f,
                    .noise_type = BranchNoiseType::NONE,
                    .stroke = BranchStroke::SCAN};
  sim.regrow(p);
  const uint32_t drops = sim.stats().dropped_spawns;
  const uint32_t compactions = sim.stats().compactions;
  HS_EXPECT_GT(sim.stats().live_blocks, 0u);
  HS_EXPECT_GT(drops, 0u);

  p.seeds = 2u;
  p.subdivisions = 2u;
  sim.set_params(p);
  uint32_t new_roots = 0u;
  for (int frame = 0; frame < 40 && new_roots < p.seeds; ++frame) {
    sim.advance(1.0f);
    new_roots = 0u;
    for (const auto *block = sim.first_block(); block;
         block = sim.next_block(block)) {
      if (block->is_live() && block->base_time > 0u)
        ++new_roots;
    }
  }
  HS_EXPECT_EQ(new_roots, p.seeds);
  HS_EXPECT_GT(sim.stats().compactions, compactions);
  HS_EXPECT_EQ(sim.stats().dropped_spawns, drops);
}

/** @brief Scan stroke metadata maintains lat bands, cap radius, turn flags, and joined slots. */
inline void test_scan_metadata_invariants() {
  OwnedSim<TestSim> o;
  o.sim->set_scan_limits(BRANCH_DEFAULT_SCAN_RUN,
                         BRANCH_DEFAULT_SCAN_JOIN_LIMIT,
                         BRANCH_DEFAULT_SCAN_SIDESHOOT_RESERVE);
  BranchingParams p = branch_configs::LICHTENBERG_PARAMS;
  p.stroke = BranchStroke::SCAN;
  p.seeds = 2;
  o.sim->regrow(p);
  for (int f = 0; f < 8; ++f)
    o.sim->advance(1.0f);

  const BranchBlockHeader *b = o.sim->first_block();
  HS_EXPECT_TRUE(b != nullptr);
  if (!b)
    return;
  HS_EXPECT_TRUE(b->is_scan());
  bool checked_group = false;
  while (b) {
    if (b->is_scan() && b->is_live()) {
      for (uint8_t r = b->retired_count; r < b->run_count; ++r) {
        const BranchRunHeader &rh = o.sim->run_header(*b, r);
        if (rh.is_dead() || rh.node_count == 0u)
          continue;
        const BranchScanGroupRecord &grp = o.sim->scan_group_record(*b, r);
        HS_EXPECT_LE(grp.lat_min_i16, grp.lat_max_i16);
        const math::Vector cap_axis =
            Animation::branch_decode_octahedral(grp.cap_oct_x, grp.cap_oct_y);
        const float cap_rad =
            (static_cast<float>(grp.cap_radius_u16) / 65535.0f) * math::PI_F +
            1e-3f;
        math::Vector join_p{};
        bool have_join = false;
        if (!rh.owns_first() && rh.parent_run != BranchRunHeader::NO_PARENT &&
            rh.parent_run >= b->dropped_count) {
          join_p =
              o.sim->read_plot_node(*b, rh.parent_run, rh.parent_node).pos();
          have_join = true;
        }
        if (have_join) {
          const float jd = Animation::detail::unit_arc(cap_axis, join_p);
          HS_EXPECT_LE(jd, cap_rad);
        }
        auto member_start = join_p;
        const float unit =
            Animation::detail::decode_arc_unit(grp.arc_unit_code);
        for (uint8_t k = 0u; k < rh.node_count; ++k) {
          const BranchScanNode sn = o.sim->read_scan_node(*b, r, k);
          if (sn.base.member_end()) {
            if (k > 0u || have_join) {
              const float arc =
                  Animation::detail::unit_arc(member_start, sn.base.pos());
              HS_EXPECT_GE(sn.arc_units * unit, arc);
              HS_EXPECT_LT(sn.arc_units * unit - arc, unit);
            }
            member_start = sn.base.pos();
          }
          HS_EXPECT_GE(sn.lat_i16, grp.lat_min_i16 - 2);
          HS_EXPECT_LE(sn.lat_i16, grp.lat_max_i16 + 2);
          const float d = Animation::detail::unit_arc(cap_axis, sn.base.pos());
          HS_EXPECT_LE(d, cap_rad);
          checked_group = true;
        }
        const BranchJoinedEntry *je = o.sim->scan_joined_entries(*b, r);
        HS_EXPECT_LE(grp.joined_cap, o.sim->scan_join_limit_value());
        for (uint8_t j = 0u; j < grp.joined_cap; ++j) {
          if (!je[j].is_empty() && !je[j].is_block_slot()) {
            HS_EXPECT_TRUE(je[j].index() < b->run_count);
          }
        }
      }
    }
    b = o.sim->next_block(b);
  }
  HS_EXPECT_TRUE(checked_group);

  p.root_layout = BranchRootLayout::LOOP;
  p.tropism = 0.5f;
  p.seeds = 6;
  p.subdivisions = 0;
  p.fork_depth = 0;
  o.sim->regrow(p);
  bool checked_turn = false;
  for (b = o.sim->first_block(); b; b = o.sim->next_block(b)) {
    if (!b->is_scan() || !b->is_live())
      continue;
    for (uint8_t r = b->retired_count; r < b->run_count; ++r) {
      const auto &run = o.sim->run_header(*b, r);
      if (run.is_dead() || !run.owns_first() || run.node_count < 2)
        continue;
      auto previous = o.sim->read_scan_node(*b, r, 0).base.pos();
      for (uint8_t k = 1; k < run.node_count; ++k) {
        const auto node = o.sim->read_scan_node(*b, r, k);
        if (!node.base.member_end())
          continue;
        const auto current = node.base.pos();
        const auto midpoint = (previous + current).normalized();
        constexpr float MARGIN = 2 * Animation::detail::LAT_QUANTUM;
        if (midpoint.y > std::max(previous.y, current.y) + MARGIN ||
            midpoint.y < std::min(previous.y, current.y) - MARGIN) {
          HS_EXPECT_TRUE(node.turn_flag & 1u);
          checked_turn = true;
        }
        previous = current;
      }
    }
  }
  HS_EXPECT_TRUE(checked_turn);
}

/** @brief Scan simplification merges flat spans and keeps member ends sealed. */
inline void test_scan_simplification_seals_member_ends() {
  OwnedSim<TestSim> o;
  BranchingParams p = ForkFestFixture::STORM_PARAMS;
  p.stroke = BranchStroke::SCAN;
  p.subdivisions = 0u;
  p.noise_type = BranchNoiseType::NONE;
  p.noise_strength = 0.0f;
  p.seeds = 1u;
  p.span_arc = 0.55f;
  o.sim->regrow(p);
  o.sim->advance(1.0f);

  // Track member_end flags along run 0 across growing steered frames: once true, stays true.
  bool sealed_flags[64]{};
  bool saw_simplified_interior = false;
  for (int f = 0; f < 30; ++f) {
    o.sim->advance(1.0f);
    const BranchBlockHeader *b = o.sim->first_block();
    if (!b || !b->is_live() || !b->is_scan())
      continue;
    const BranchRunHeader &rh = o.sim->run_header(*b, 0u);
    for (uint8_t k = 0u; k < rh.node_count; ++k) {
      const BranchScanNode sn = o.sim->read_scan_node(*b, 0u, k);
      if (sealed_flags[k]) {
        HS_EXPECT_TRUE(sn.base.member_end());
      }
      if (sn.base.member_end())
        sealed_flags[k] = true;
      if (k > 0u && k + 1u < rh.node_count && !sn.base.member_end())
        saw_simplified_interior = true;
    }
  }
  HS_EXPECT_TRUE(saw_simplified_interior);
}

/** @brief An idle frame preserves the scan block bytes. */
inline void test_scan_idle_frame_preserves_block_bytes() {
  OwnedSim<TestSim> o;
  BranchingParams p = ForkFestFixture::STORM_PARAMS;
  p.stroke = BranchStroke::SCAN;
  p.noise_type = BranchNoiseType::NONE;
  p.noise_strength = 0.0f;
  p.seeds = 1u;
  p.span_arc = 0.55f;
  p.growth_mode = BranchGrowthMode::BURST;
  p.subdivisions = 3u;
  p.max_depth = 1u;
  p.fade_seconds = 10.0f;
  o.sim->regrow(p);
  for (int f = 0; f < 32; ++f)
    o.sim->advance(1.0f);
  std::vector<uint8_t> snap_before, snap_after;
  const auto snap_first_block = [&](std::vector<uint8_t> &out) {
    const BranchBlockHeader *b = o.sim->first_block();
    HS_EXPECT_TRUE(b != nullptr);
    if (!b)
      return;
    const auto *ptr = reinterpret_cast<const uint8_t *>(b);
    out.assign(ptr, ptr + b->byte_size());
  };
  snap_first_block(snap_before);
  if (snap_before.empty())
    return;
  o.sim->advance(0.05f);
  snap_first_block(snap_after);
  if (snap_after.empty())
    return;
  HS_EXPECT_EQ(snap_after.size(), snap_before.size());
  HS_EXPECT_TRUE(snap_before == snap_after);
}

/** @brief Relay staggers root spawns while burst spawns them together. */
inline void test_relay_stagger() {
  OwnedSim<TestSim> relay_sim;
  BranchingParams rp{};
  rp.growth_mode = BranchGrowthMode::RELAY;
  rp.root_layout = BranchRootLayout::BIPOLAR;
  rp.seeds = 8u;
  rp.max_depth = 1u;
  rp.span_arc = 1.55f;
  rp.growth_speed = 2.6f;
  rp.fade_seconds = 1.9f;
  rp.subdivisions = 2u;
  rp.fork_depth = 0u;
  rp.noise_type = BranchNoiseType::NONE;
  relay_sim.sim->regrow(rp);
  HS_EXPECT_EQ(relay_sim.sim->stats().live_blocks, 1u);

  for (int f = 0; f < 16; ++f)
    relay_sim.sim->advance(1.0f);
  HS_EXPECT_GE(relay_sim.sim->stats().live_blocks, 8u);
  uint32_t prev_base = 0u;
  uint32_t distinct_bases = 0u;
  for (const BranchBlockHeader *b = relay_sim.sim->first_block(); b;
       b = relay_sim.sim->next_block(b)) {
    if (!b->is_live())
      continue;
    if (distinct_bases == 0u || b->base_time != prev_base) {
      ++distinct_bases;
      prev_base = b->base_time;
    }
  }
  HS_EXPECT_GT(distinct_bases, 1u);

  BranchingParams bp = rp;
  bp.growth_mode = BranchGrowthMode::BURST;
  bp.seeds = 4u;
  relay_sim.sim->regrow(bp);
  HS_EXPECT_EQ(relay_sim.sim->stats().live_blocks, 4u);
}

/** @brief Adaptive subdivisions cap short arcs and retain long-arc depth. */
inline void test_adaptive_subdivisions() {
  auto count_nodes_for_arc = [&](BranchMidpointMode motif, uint8_t subdivs,
                                 float span_arc) -> uint32_t {
    OwnedSim<TestSim> sim;
    BranchingParams ap{};
    ap.growth_mode = BranchGrowthMode::BURST;
    ap.root_layout = BranchRootLayout::SINGLE;
    ap.seeds = 1u;
    ap.max_depth = 1u;
    ap.span_arc = span_arc;
    ap.midpoint_mode = motif;
    ap.subdivisions = subdivs;
    ap.fork_depth = 0u;
    ap.jaggedness = 0.0f;
    ap.noise_type = BranchNoiseType::NONE;
    ap.interval_jitter = 0.0f;
    ap.angle_jitter = 0.0f;
    sim.sim->regrow(ap);
    return sim.sim->stats().live_nodes;
  };

  HS_EXPECT_EQ(count_nodes_for_arc(BranchMidpointMode::LIGHTNING, 5u, 1.55f),
               33u);
  HS_EXPECT_EQ(count_nodes_for_arc(BranchMidpointMode::LIGHTNING, 5u, 0.14f),
               5u);
  HS_EXPECT_EQ(count_nodes_for_arc(BranchMidpointMode::LIGHTNING, 5u, 0.03f),
               2u);
  HS_EXPECT_GT(count_nodes_for_arc(BranchMidpointMode::KOCH, 4u, 1.57f), 200u);
}

/**
 * @brief Advances a growing root while its handle remains valid.
 * @param sim Simulator owning the root.
 * @param root Live root block.
 * @param max_frames Maximum number of simulation steps.
 * @return The finished root, or null on timeout or retirement.
 */
inline const BranchBlockHeader *
finish_root(TestSim &sim, const BranchBlockHeader *root, int max_frames) {
  const uint16_t slot = root->slot;
  const uint8_t generation = sim.handle(slot).generation;
  for (int f = 0; f < max_frames && root && root->is_growing(); ++f) {
    sim.advance(1.0f);
    root = sim.block_by_slot(slot, generation);
  }
  HS_EXPECT_TRUE(root && !root->is_growing());
  return root && !root->is_growing() ? root : nullptr;
}

/** @brief A steered Scan chain that stops one hop early joins every apical child. */
inline void test_steered_scan_early_stop_joins_apical_children() {
  OwnedSim<TestSim> o;
  auto &sim = *o.sim;
  BranchingParams p{};
  p.growth_mode = BranchGrowthMode::BURST;
  p.root_layout = BranchRootLayout::SINGLE;
  p.seeds = 1u;
  p.max_depth = 2u;
  p.branches = 2u;
  p.termination_chance = 0.0f;
  p.interval_jitter = 0.0f;
  p.subdivisions = 0u;
  p.fork_depth = 0u;
  p.midpoint_fork = 0.0f;
  p.noise_type = BranchNoiseType::NONE;
  p.stroke = BranchStroke::SCAN;
  p.fade_seconds = 30.0f;
  // Reserves one node past a full run; the stop test fires a hop earlier.
  p.span_arc = static_cast<float>(BRANCH_DEFAULT_SCAN_RUN - 1u) *
                   Animation::BRANCH_MAX_ARC_STEP +
               4e-6f;
  sim.regrow(p);

  const BranchBlockHeader *root = sim.first_block();
  HS_EXPECT_TRUE(root && root->is_scan() && root->is_steered());
  if (!root || !root->is_scan() || !root->is_steered())
    return;
  HS_EXPECT_EQ(root->run_count, 2u);
  root = finish_root(sim, root, 240);
  if (!root)
    return;
  HS_EXPECT_EQ(sim.run_header(*root, 0u).node_count, BRANCH_DEFAULT_SCAN_RUN);
  HS_EXPECT_EQ(sim.run_header(*root, 1u).node_count, 0u);
  const BranchScanGroupRecord &grp = sim.scan_group_record(*root, 0u);
  const BranchJoinedEntry *je = sim.scan_joined_entries(*root, 0u);
  uint8_t joined = 0u;
  for (uint8_t j = 0u; j < grp.joined_cap; ++j)
    joined += je[j].is_block_slot() ? 1u : 0u;
  HS_EXPECT_EQ(joined, p.branches);
}

/** @brief Changing Scan limits mid-growth keeps the steered block's reserved run layout. */
inline void test_steered_scan_limit_change_keeps_layout() {
  OwnedSim<TestSim> o;
  auto &sim = *o.sim;
  BranchingParams p{};
  p.growth_mode = BranchGrowthMode::BURST;
  p.root_layout = BranchRootLayout::SINGLE;
  p.seeds = 1u;
  p.max_depth = 1u;
  p.interval_jitter = 0.0f;
  p.subdivisions = 0u;
  p.fork_depth = 0u;
  p.midpoint_fork = 0.0f;
  p.noise_type = BranchNoiseType::NONE;
  p.stroke = BranchStroke::SCAN;
  p.growth_speed = 0.3f;
  p.fade_seconds = 30.0f;
  p.span_arc = 60.0f * Animation::BRANCH_MAX_ARC_STEP;
  sim.regrow(p);
  sim.advance(1.0f);

  const BranchBlockHeader *root = sim.first_block();
  HS_EXPECT_TRUE(root && root->is_scan() && root->is_steered());
  if (!root || !root->is_scan() || !root->is_steered())
    return;
  HS_EXPECT_GT(root->run_count, 2u);
  HS_EXPECT_LT(sim.run_header(*root, 0u).node_count, 8u);
  sim.set_scan_limits(8u, BRANCH_DEFAULT_SCAN_JOIN_LIMIT,
                      BRANCH_DEFAULT_SCAN_SIDESHOOT_RESERVE);
  root = finish_root(sim, root, 480);
  if (!root)
    return;
  HS_EXPECT_LE(sim.run_payload_offset(*root, root->run_count),
               root->byte_size());
  for (uint8_t r = 0u; r + 1u < root->run_count; ++r) {
    HS_CONTEXT("run", r);
    if (sim.run_header(*root, r + 1u).node_count == 0u)
      break;
    HS_EXPECT_EQ(sim.run_header(*root, r).node_count, BRANCH_DEFAULT_SCAN_RUN);
    HS_EXPECT_GT(sim.scan_group_record(*root, r + 1u).joined_cap, 0u);
  }
}

/**
 * @brief Steered Scan root whose last run takes two forced side shoots.
 * @return Branching parameters for the forced side-shoot fixtures.
 */
inline BranchingParams forced_side_shoot_scan_params() {
  BranchingParams p{};
  p.growth_mode = BranchGrowthMode::BURST;
  p.root_layout = BranchRootLayout::SINGLE;
  p.seeds = 1u;
  p.max_depth = 2u;
  p.branches = 2u;
  p.termination_chance = 0.0f;
  p.interval_jitter = 0.0f;
  p.subdivisions = 0u;
  p.fork_depth = 1u;
  // Saturate the side-shoot chance for every eligible hop.
  p.midpoint_fork = 3.0f;
  p.fork_scale = 0.2f;
  p.noise_type = BranchNoiseType::NONE;
  p.stroke = BranchStroke::SCAN;
  p.fade_seconds = 30.0f;
  p.fork_ttl = 1.0f;
  // Six full runs; the apical split ends the last one.
  p.span_arc = static_cast<float>(6u * BRANCH_DEFAULT_SCAN_RUN - 1u) *
               Animation::BRANCH_MAX_ARC_STEP;
  return p;
}

/**
 * @brief Grows the root to its end.
 * @param sim Simulator seeded with forced_side_shoot_scan_params().
 * @return The finished root block, or null on failure.
 */
inline const BranchBlockHeader *grow_forced_side_shoot_root(TestSim &sim) {
  const BranchBlockHeader *root = sim.first_block();
  HS_EXPECT_TRUE(root && root->is_scan() && root->is_steered());
  if (!root || !root->is_scan() || !root->is_steered())
    return nullptr;
  root = finish_root(sim, root, 480);
  if (!root)
    return nullptr;
  const uint16_t slot = root->slot;
  const uint8_t generation = sim.handle(slot).generation;
  // The chain-end event that splits the root can land on a later frame.
  for (int f = 0; f < 4; ++f)
    sim.advance(1.0f);
  root = sim.block_by_slot(slot, generation);
  HS_EXPECT_TRUE(root != nullptr);
  return root;
}

/** @brief Every side shoot and apical child of a steered Scan run is joined. */
inline void test_steered_scan_side_shoots_all_joined() {
  OwnedSim<TestSim> o;
  auto &sim = *o.sim;
  const BranchingParams p = forced_side_shoot_scan_params();
  sim.regrow(p);
  const BranchBlockHeader *root = grow_forced_side_shoot_root(sim);
  if (!root)
    return;
  HS_EXPECT_EQ(root->run_count, 6u);
  const uint8_t last_run = static_cast<uint8_t>(root->run_count - 1u);
  const uint8_t end_node =
      static_cast<uint8_t>(sim.run_header(*root, last_run).node_count - 1u);

  std::array<uint8_t, 256> shoots_per_run{};
  uint32_t apical = 0u;
  for (const auto *b = sim.first_block(); b; b = sim.next_block(b)) {
    if (!b->is_live() || b->parent_slot != root->slot)
      continue;
    if (b->parent_run == last_run && b->parent_node == end_node)
      ++apical;
    else
      ++shoots_per_run[b->parent_run];
    HS_CONTEXT("parent_run", b->parent_run);
    HS_CONTEXT("parent_node", b->parent_node);
    HS_EXPECT_TRUE(branch_configs::joined_to_parent(
        sim.scan_run(*root, b->parent_run), b->slot));
  }
  HS_EXPECT_EQ(apical, uint32_t{p.branches});
  HS_EXPECT_GE(shoots_per_run[last_run], uint8_t{2});
  HS_EXPECT_EQ(sim.stats().dropped_forks, 0u);
}

/** @brief A capped join limit keeps the apical children's slots in the end run. */
inline void test_steered_scan_capped_joins_keep_apical_slots() {
  OwnedSim<TestSim> o;
  auto &sim = *o.sim;
  const BranchingParams p = forced_side_shoot_scan_params();
  sim.set_scan_limits(BRANCH_DEFAULT_SCAN_RUN, 3u, 1u);
  sim.regrow(p);
  const BranchBlockHeader *root = grow_forced_side_shoot_root(sim);
  if (!root)
    return;
  const uint8_t last_run = static_cast<uint8_t>(root->run_count - 1u);
  const uint8_t end_node =
      static_cast<uint8_t>(sim.run_header(*root, last_run).node_count - 1u);

  uint32_t apical = 0u;
  uint32_t end_run_shoots = 0u;
  for (const auto *b = sim.first_block(); b; b = sim.next_block(b)) {
    if (!b->is_live() || b->parent_slot != root->slot ||
        b->parent_run != last_run)
      continue;
    if (b->parent_node != end_node) {
      ++end_run_shoots;
      continue;
    }
    ++apical;
    HS_EXPECT_TRUE(branch_configs::joined_to_parent(
        sim.scan_run(*root, last_run), b->slot));
  }
  HS_EXPECT_EQ(apical, uint32_t{p.branches});
  HS_EXPECT_GE(end_run_shoots, 2u);
}

/** @brief Terminal planned runs reserve only the relay graft, if any. */
inline void test_planned_scan_terminal_joins() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  auto p = forced_side_shoot_scan_params();
  p.max_depth = 1u;
  p.span_arc = 0.12f;
  p.subdivisions = 2u;
  p.fork_depth = 0u;
  for (auto mode : {BranchGrowthMode::BURST, BranchGrowthMode::RELAY}) {
    p.growth_mode = mode;
    sim.regrow(p);
    const auto *root = sim.first_block();
    HS_EXPECT_TRUE(root && root->run_count == 1u);
    if (!root || root->run_count != 1u)
      return;
    HS_EXPECT_EQ(sim.scan_group_record(*root, 0u).joined_cap,
                 mode == BranchGrowthMode::RELAY ? 1u : 0u);
  }
}

/** @brief Terminal steered runs leave the end joins open for side shoots. */
inline void test_steered_scan_terminal_joins() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  auto p = forced_side_shoot_scan_params();
  p.max_depth = 1u;
  p.branches = 6u;
  sim.regrow(p);
  const auto *root = grow_forced_side_shoot_root(sim);
  if (!root)
    return;
  const uint8_t last_run = root->run_count - 1u;
  HS_EXPECT_EQ(sim.scan_group_record(*root, last_run).joined_cap,
               sim.scan_group_record(*root, 0u).joined_cap);
  uint32_t shoots = 0u;
  for (const auto *b = sim.first_block(); b; b = sim.next_block(b)) {
    if (!b->is_live() || b->parent_slot != root->slot ||
        b->parent_run != last_run)
      continue;
    ++shoots;
    HS_EXPECT_TRUE(branch_configs::joined_to_parent(
        sim.scan_run(*root, last_run), b->slot));
  }
  HS_EXPECT_GE(shoots, 2u);
}

/**
 * @brief Finds the first run without an in-block parent.
 * @param sim Simulation that owns the block.
 * @param block Block to search.
 * @param start First run index to inspect.
 * @return Matching index or the block's run count.
 */
inline uint8_t find_main_run(const TestSim &sim, const BranchBlockHeader &block,
                             uint8_t start) {
  while (start < block.run_count &&
         sim.run_header(block, start).parent_run != BranchRunHeader::NO_PARENT)
    ++start;
  return start;
}

/** @brief Planned forks use only the slots left after the apical split. */
inline void test_planned_scan_capped_joins_keep_apical_slots() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  auto p = forced_side_shoot_scan_params();
  p.span_arc = 0.12f;
  p.subdivisions = 2u;
  p.branches = 6u;
  p.midpoint_fork = 1.0f;
  p.steering_mode = BranchSteeringMode::DEFLECT;
  sim.regrow(p);
  sim.advance(8.0f);
  const auto *root = sim.first_block();
  HS_EXPECT_TRUE(root && root->run_count == 6u);
  if (!root || root->run_count != 6u)
    return;
  const uint8_t main_run = find_main_run(sim, *root, 0u);
  HS_EXPECT_LT(main_run, root->run_count);
  if (main_run == root->run_count)
    return;
  const auto run = sim.scan_run(*root, main_run);
  uint32_t forks = 0u;
  for (uint8_t j = 0u; j < run.group.joined_cap; ++j)
    forks += !run.joined[j].is_empty() && !run.joined[j].is_block_slot();
  HS_EXPECT_EQ(forks, 2u);

  uint32_t apical = 0u;
  for (const auto *b = sim.first_block(); b; b = sim.next_block(b)) {
    if (!b->is_live() || b->parent_slot != root->slot)
      continue;
    ++apical;
    HS_EXPECT_TRUE(branch_configs::joined_to_parent(
        sim.scan_run(*root, main_run), b->slot));
  }
  HS_EXPECT_EQ(apical, uint32_t{p.branches});
}

/** @brief A planned chain splits at its last stored node across the time window. */
inline void test_planned_scan_split_keeps_visible_endpoint() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  BranchingParams p = ForkFestFixture::STORM_PARAMS;
  p.growth_mode = BranchGrowthMode::BURST;
  p.root_layout = BranchRootLayout::SINGLE;
  p.stroke = BranchStroke::SCAN;
  p.seeds = 1;
  p.seed = 1337;
  p.subdivisions = 6;
  p.max_depth = 2;
  p.fork_depth = 0;
  p.branches = 2;
  p.growth_speed = 0.1f;
  p.span_arc = 2.0f;
  p.interval_jitter = 0.0f;
  p.jaggedness = 0.1f;
  p.fade_seconds = 0.4f;
  p.noise_type = BranchNoiseType::NONE;
  p.steering_mode = BranchSteeringMode::DEFLECT;
  sim.regrow(p);
  const BranchBlockHeader *root = sim.first_block();
  HS_EXPECT_TRUE(root != nullptr);
  if (!root)
    return;
  HS_EXPECT_GT(root->run_count, 1u);
  HS_EXPECT_EQ(sim.stats().scheduled_chains, 0u);
  HS_EXPECT_EQ(sim.stats().live_runs, root->run_count);
  for (uint8_t run = 0; run < root->run_count; ++run)
    HS_EXPECT_FALSE(sim.run_header(*root, run).is_dead());
  const uint16_t root_slot = root->slot;
  const uint8_t last_run = root->run_count - 1u;
  const uint8_t last_node = sim.run_header(*root, last_run).node_count - 1u;
  const auto endpoint = sim.read_plot_node(*root, last_run, last_node).pos();

  size_t children = 0;
  for (int frame = 0; frame < 512 && children == 0; ++frame) {
    sim.advance(1.0f);
    sim.compact_now();
    for (auto *block = sim.first_block(); block;
         block = sim.next_block(block)) {
      if (!block->is_live() || block->parent_slot != root_slot)
        continue;
      ++children;
      HS_EXPECT_EQ(block->parent_run, last_run);
      HS_EXPECT_EQ(block->parent_node, last_node);
      for (uint8_t run = block->dropped_count; run < block->run_count; ++run) {
        const auto &header = sim.run_header(*block, run);
        if (header.parent_run == BranchRunHeader::NO_PARENT) {
          const auto start = sim.read_plot_node(*block, run, 0).pos();
          HS_EXPECT_LT((start - endpoint).length(), 1e-4f);
        }
      }
    }
  }
  HS_EXPECT_EQ(children, 2u);
}

/** @brief Endpoint splits honor fan angle, leader bias and pruning depth. */
inline void test_endpoint_split_fan_and_pruning() {
  const auto check = [](uint8_t branches, float leader_bias) {
    HS_CONTEXT("branches", branches);
    HS_CONTEXT("leader_bias", static_cast<int>(leader_bias));
    OwnedSim<TestSim> owned;
    auto &sim = *owned.sim;
    const BranchingParams p{.growth_mode = BranchGrowthMode::BURST,
                            .root_layout = BranchRootLayout::SINGLE,
                            .seeds = 1,
                            .max_depth = 3,
                            .branches = branches,
                            .branch_angle_rad = 0.6f,
                            .asymmetry = 0.0f,
                            .spiral = 0.0f,
                            .span_arc = 0.4f,
                            .fork_scale = 0.75f,
                            .speed_scale = 1.0f,
                            .angle_jitter = 0.0f,
                            .interval_jitter = 0.0f,
                            .termination_chance = 1.0f,
                            .subdivisions = 0,
                            .fork_depth = 0,
                            .midpoint_fork = 0.0f,
                            .leader_bias = leader_bias,
                            .tropism = 0.0f,
                            .growth_speed = 2.0f,
                            .max_active_tips = 16,
                            .fade_seconds = 4.0f,
                            .fork_ttl = 1.0f,
                            .noise_type = BranchNoiseType::NONE,
                            .steering_mode = BranchSteeringMode::DEFLECT,
                            .noise_strength = 0.0f,
                            .seed = 1337,
                            .stroke = BranchStroke::PLOT};
    sim.regrow(p);
    for (int frame = 0; frame < 16; ++frame)
      sim.advance(1.0f);
    const auto children_of = [&](const BranchBlockHeader &parent) {
      std::vector<const BranchBlockHeader *> children;
      for (auto *b = sim.first_block(); b; b = sim.next_block(b))
        if (b->is_live() && b->parent_slot == parent.slot)
          children.push_back(b);
      return children;
    };
    const auto *root = sim.first_block();
    HS_EXPECT_TRUE(root);
    if (!root)
      return;
    const auto children = children_of(*root);
    HS_EXPECT_EQ(children.size(), branches);
    for (const auto *child : children)
      HS_EXPECT_EQ(children_of(*child).size(), 1u);
    if (branches != 2 || children.size() != 2)
      return;

    const auto count = sim.run_header(*root, 0).node_count;
    HS_EXPECT_GE(count, 2u);
    if (count < 2)
      return;
    const auto joint = sim.read_plot_node(*root, 0, count - 1).pos();
    const auto incoming =
        math::cross(sim.read_plot_node(*root, 0, count - 2).pos(), joint);
    std::array<float, 2> turns{};
    for (size_t i = 0; i < turns.size(); ++i) {
      const auto &child = *children[i];
      HS_EXPECT_GE(sim.run_header(child, 0).node_count, 2u);
      if (sim.run_header(child, 0).node_count < 2)
        return;
      const auto outgoing =
          math::cross(joint, sim.read_plot_node(child, 0, 1).pos());
      turns[i] = atan2f(math::dot(joint, math::cross(incoming, outgoing)),
                        math::dot(incoming, outgoing));
    }
    if (leader_bias == 0.0f) {
      constexpr float OCT_TOLERANCE = 0.02f;
      HS_EXPECT_NEAR(std::min(turns[0], turns[1]), -p.branch_angle_rad,
                     OCT_TOLERANCE);
      HS_EXPECT_NEAR(std::max(turns[0], turns[1]), p.branch_angle_rad,
                     OCT_TOLERANCE);
    } else {
      HS_EXPECT_LT(std::fabs(turns[0]), std::fabs(turns[1]));
    }
  };
  check(3, 0.0f);
  check(2, 0.0f);
  check(2, 1.0f);
}

/** @brief A split continues forward after a terminal Scan run seal. */
inline void test_planned_scan_terminal_continuation_heading() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  sim.set_scan_limits(2u, BRANCH_DEFAULT_SCAN_JOIN_LIMIT);
  BranchingParams p = ForkFestFixture::STORM_PARAMS;
  p.growth_mode = BranchGrowthMode::BURST;
  p.root_layout = BranchRootLayout::SINGLE;
  p.stroke = BranchStroke::SCAN;
  p.seeds = 1;
  p.seed = 1337;
  p.subdivisions = 2;
  p.max_depth = 2;
  p.fork_depth = 0;
  p.branches = 1;
  p.asymmetry = 0.0f;
  p.angle_jitter = 0.0f;
  p.interval_jitter = 0.0f;
  p.jaggedness = 0.0f;
  p.noise_type = BranchNoiseType::NONE;
  p.steering_mode = BranchSteeringMode::DEFLECT;
  sim.regrow(p);

  const auto *root = sim.first_block();
  HS_EXPECT_TRUE(root && root->run_count >= 2);
  if (!root || root->run_count < 2)
    return;
  const uint16_t root_slot = root->slot;
  const uint8_t last_run = root->run_count - 1u;
  const auto &terminal = sim.run_header(*root, last_run);
  HS_EXPECT_TRUE(terminal.is_continuation());
  HS_EXPECT_EQ(terminal.node_count, 1u);
  const auto endpoint = sim.read_plot_node(*root, last_run, 0).pos();
  const auto predecessor = sim.read_plot_node(*root, last_run - 1u, 0).pos();
  const auto incoming = endpoint - predecessor;

  for (int frame = 0; frame < 512; ++frame) {
    sim.advance(1.0f);
    for (const auto *block = sim.first_block(); block;
         block = sim.next_block(block)) {
      if (!block->is_live() || block->parent_slot != root_slot)
        continue;
      const auto outgoing = sim.read_plot_node(*block, 0, 1).pos() -
                            sim.read_plot_node(*block, 0, 0).pos();
      HS_EXPECT_GT(math::dot(incoming.normalized(), outgoing.normalized()),
                   0.9f);
      return;
    }
  }
  HS_EXPECT(false, "no child block was found after the terminal run");
}

/** @brief Retiring a fork's first run releases its growth count during a tail. */
inline void test_fork_count_released_when_root_retires() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  sim.set_scan_limits(3u, 8u);
  BranchingParams p = ForkFestFixture::STORM_PARAMS;
  p.growth_mode = BranchGrowthMode::BURST;
  p.root_layout = BranchRootLayout::SINGLE;
  p.stroke = BranchStroke::SCAN;
  p.seeds = 1u;
  p.max_depth = 1u;
  p.fork_depth = 1u;
  p.midpoint_fork = 1.0f;
  p.growth_speed = 0.35f;
  p.fade_seconds = 0.1f;
  p.interval_jitter = 0.0f;
  p.animate_noise = false;
  sim.regrow(p);
  const auto *root = sim.first_block();
  HS_EXPECT_TRUE(root != nullptr);
  if (!root)
    return;

  const uint16_t slot = root->slot;
  const auto generation = sim.handle(slot).generation;
  bool growing_tail_after_retirement = false;
  for (int frame = 0; frame < 512; ++frame) {
    sim.advance(1.0f);
    root = sim.block_by_slot(slot, generation);
    if (!root || !root->is_live())
      break;
    for (uint8_t run = root->retired_count; run < root->run_count; ++run) {
      const auto &tail = sim.run_header(*root, run);
      if (tail.is_dead() || tail.generation() == 0u || !tail.is_continuation())
        continue;
      uint8_t parent = tail.parent_run;
      while (parent >= root->retired_count) {
        const auto &header = sim.run_header(*root, parent);
        if (!header.is_continuation())
          break;
        parent = header.parent_run;
      }
      if (parent >= root->retired_count)
        continue;
      std::array<uint32_t, BRANCH_DEFAULT_SCAN_RUN> births{};
      sim.decode_run_births(*root, run, births.data());
      growing_tail_after_retirement |=
          births[tail.node_count - 1u] > sim.frame_end_q8();
    }
  }
  HS_EXPECT_TRUE(growing_tail_after_retirement);
  HS_EXPECT_TRUE(!root || !root->is_live());
  const auto &tips = sim.tip_pool();
  const auto live_tips =
      std::count_if(tips.begin(), tips.end(), [](const BranchTip &tip) {
        return tip.active() && tip.growing();
      });
  HS_EXPECT_EQ(sim.stats().growing_chains, static_cast<uint32_t>(live_tips));
}

/** @brief A rejected staggered RELAY root counts as a lost spawn and event. */
inline void test_relay_root_requires_event_slot() {
  using Sim = BranchGrowth<144, 65536, 16, 6, 10>;
  OwnedSim<Sim> owned;
  BranchingParams p{.growth_mode = BranchGrowthMode::RELAY,
                    .root_layout = BranchRootLayout::SCATTER,
                    .seeds = Sim::EVENT_CAPACITY + 2,
                    .fork_depth = 0};
  owned.sim->regrow(p);
  const auto &stats = owned.sim->stats();
  HS_EXPECT_EQ(stats.active_tips, 1u);
  HS_EXPECT_EQ(stats.dropped_events, 2u);
  HS_EXPECT_EQ(stats.dropped_spawns, stats.dropped_events);
}

/** @brief A lost steered chain end drops its relay graft or apical children. */
inline void test_steered_chain_end_requires_event_slot() {
  using Sim = BranchGrowth<144, 65536, 16, 6, 10>;
  OwnedSim<Sim> owned;
  auto &sim = *owned.sim;
  for (uint8_t depth = 1; depth <= 2; ++depth) {
    BranchingParams p{.growth_mode = BranchGrowthMode::RELAY,
                      .root_layout = BranchRootLayout::SCATTER,
                      .seeds = Sim::EVENT_CAPACITY + 1,
                      .max_depth = depth,
                      .branches = 3,
                      .span_arc = 0.8f,
                      .interval_jitter = 0.0f,
                      .subdivisions = 0,
                      .fork_depth = 0,
                      .growth_speed = 0.5f};
    sim.regrow(p);
    HS_EXPECT_EQ(sim.stats().active_tips, 1u);
    HS_EXPECT_EQ(sim.stats().dropped_events, 0u);
    p.growth_speed = 16.0f;
    sim.set_params(p);
    sim.advance(2.0f);
    HS_EXPECT_EQ(sim.stats().active_tips, 0u);
    HS_EXPECT_EQ(sim.stats().dropped_events, 1u);
    HS_EXPECT_EQ(sim.stats().dropped_spawns, depth == 1u ? 1u : p.branches);
  }
}

/** @brief Planned roots and their forks require separate event slots. */
inline void test_planned_spawn_requires_event_slot() {
  OwnedSim<BranchGrowth<144, 65536, 16, 6, 10>> owned;
  BranchingParams p{};
  p.growth_mode = BranchGrowthMode::BURST;
  p.root_layout = BranchRootLayout::SCATTER;
  p.seeds = 6;
  p.span_arc = 1.0f;
  p.interval_jitter = 0.0f;
  p.subdivisions = 2;
  p.fork_depth = 1;
  p.midpoint_fork = 1.0f;
  p.steering_mode = BranchSteeringMode::DEFLECT;
  p.noise_type = BranchNoiseType::NONE;
  owned.sim->regrow(p);
  const auto &stats = owned.sim->stats();
  HS_EXPECT_EQ(stats.dropped_spawns, 1u);
  HS_EXPECT_EQ(stats.dropped_events, 1u);
  HS_EXPECT_EQ(stats.active_tips, 5u);
  HS_EXPECT_EQ(stats.live_blocks, 5u);

  OwnedSim<BranchGrowth<144, 65536, 16, 6, 11>> partial;
  auto &sim = *partial.sim;
  sim.regrow(p);
  HS_EXPECT_EQ(sim.stats().live_blocks, 6u);
  HS_EXPECT_EQ(sim.stats().dropped_spawns, 0u);
  HS_EXPECT_EQ(sim.stats().dropped_events, 1u);
  HS_EXPECT_GT(sim.stats().dropped_forks, 0u);
  const auto *last = sim.first_block();
  for (int i = 1; i < p.seeds; ++i)
    last = sim.next_block(last);
  HS_EXPECT_TRUE(last);
  if (!last)
    return;
  bool saw_fork = false;
  for (uint8_t r = 0; r < last->run_count; ++r) {
    const auto &run = sim.run_header(*last, r);
    const bool fork = run.generation() > 0u;
    saw_fork |= fork;
    HS_EXPECT_EQ(run.is_dead(), fork);
  }
  HS_EXPECT_TRUE(saw_fork);
}

/** @brief Fractional steps carry sub-tick time across advances. */
inline void test_fractional_clock() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  BranchingParams p{};
  p.growth_mode = BranchGrowthMode::BURST;
  p.seeds = 1;
  for (int steps : {1, 16, 30, 60}) {
    sim.regrow(p);
    for (int step = 0; step < steps; ++step)
      sim.advance(16.0f / steps);
    HS_EXPECT_EQ(sim.frame_end_q8(), 16u * BRANCH_TIME_SCALE);
  }
  sim.regrow(p);
  sim.advance(0.25f / BRANCH_TIME_SCALE);
  HS_EXPECT_EQ(sim.frame_end_q8(), 0u);
  sim.advance(1.0f);
  sim.advance(0.25f / BRANCH_TIME_SCALE);
  HS_EXPECT_EQ(sim.frame_end_q8(), BRANCH_TIME_SCALE + 1u);
  sim.regrow(p);
  sim.advance(0.5f / BRANCH_TIME_SCALE);
  HS_EXPECT_EQ(sim.frame_end_q8(), 1u);
  sim.advance(std::numeric_limits<float>::min());
  HS_EXPECT_EQ(sim.frame_end_q8(), 1u);
}

/** @brief A child without a block handle cannot raise the generation record. */
inline void test_failed_child_depth() {
  OwnedSim<BranchGrowth<144, 65536, 1, 8, 16>> owned;
  auto &sim = *owned.sim;
  BranchingParams p{};
  p.growth_mode = BranchGrowthMode::BURST;
  p.root_layout = BranchRootLayout::SCATTER;
  p.seeds = 1;
  p.fork_depth = 0;
  p.max_depth = 2;
  p.termination_chance = 0.0f;
  p.fade_seconds = 8.0f;
  for (uint8_t subdivisions : {0, 2}) {
    p.subdivisions = subdivisions;
    sim.regrow(p);
    for (int frame = 0; frame < 64 && !sim.stats().dropped_spawns; ++frame)
      sim.advance(1.0f);
    HS_EXPECT_GT(sim.stats().dropped_spawns, 0u);
    HS_EXPECT_EQ(sim.stats().live_blocks, 1u);
    HS_EXPECT_EQ(sim.stats().max_generation, 0u);
  }
}

/** @brief An immediate structural commit uses the edited noise phase. */
inline void test_frozen_phase_commit() {
  OwnedSim<TestSim> immediate;
  OwnedSim<TestSim> refreshed;
  BranchingParams p{};
  p.growth_mode = BranchGrowthMode::BURST;
  p.root_layout = BranchRootLayout::SCATTER;
  p.seeds = 1;
  p.fork_depth = 0;
  p.animate_noise = false;
  for (auto *sim : {immediate.sim.get(), refreshed.sim.get()}) {
    sim->regrow(p);
    sim->set_noise_phase(0.25f);
    if (sim == refreshed.sim.get())
      sim->advance(1.0f);
    sim->commit_structural(p);
  }
  const auto *a = immediate.sim->next_block(immediate.sim->first_block());
  const auto *b = refreshed.sim->next_block(refreshed.sim->first_block());
  HS_EXPECT_TRUE(a && b);
  if (!a || !b)
    return;
  const auto actual = immediate.sim->read_plot_node(*a, 0, 0);
  const auto expected = refreshed.sim->read_plot_node(*b, 0, 0);
  HS_EXPECT_EQ(actual.noise_and_end, expected.noise_and_end);
}

/** @brief A truncated planned fork borrows its retired parent through the first hop. */
inline void test_compacted_planned_origin() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  for (auto stroke : {BranchStroke::PLOT, BranchStroke::SCAN}) {
    BranchingParams p{};
    p.stroke = stroke;
    p.root_layout = BranchRootLayout::SINGLE;
    p.growth_mode = BranchGrowthMode::BURST;
    p.seeds = 1;
    p.subdivisions = 3;
    p.fork_depth = 1;
    p.midpoint_fork = 1.0f;
    p.speed_scale = 0.4f;
    p.fork_scale = 0.66f;
    p.growth_speed = 0.1f;
    p.fade_seconds = 0.4f;
    p.span_arc = 0.4f;
    p.interval_jitter = 0.0f;
    p.jaggedness = 0.0f;
    p.noise_type = BranchNoiseType::NONE;
    p.steering_mode = BranchSteeringMode::DEFLECT;
    sim.regrow(p);
    sim.advance(33.0f);
    const auto *root = sim.first_block();
    HS_EXPECT_TRUE(root && !root->is_steered());
    if (!root)
      return;
    const auto slot = root->slot;
    const auto generation = sim.handle(slot).generation;
    uint8_t main_run = root->retired_count;
    std::vector<bool> member_ends;
    if (stroke == BranchStroke::SCAN) {
      main_run = find_main_run(sim, *root, main_run);
      HS_EXPECT_LT(main_run, root->run_count);
      if (main_run >= root->run_count)
        return;
      const auto count = sim.run_header(*root, main_run).node_count;
      for (uint8_t k = 0; k < count; ++k)
        member_ends.push_back(
            sim.read_scan_node(*root, main_run, k).base.member_end());
    }
    p.subdivisions = 0;
    sim.commit_structural(p);
    if (stroke == BranchStroke::SCAN) {
      root = sim.block_by_slot(slot, generation);
      HS_EXPECT_TRUE(root);
      if (!root)
        return;
      const auto count = sim.run_header(*root, main_run).node_count;
      HS_EXPECT_LT(count, member_ends.size());
      HS_EXPECT_GT(count, 1u);
      if (count < 2 || count >= member_ends.size())
        return;
      HS_EXPECT_FALSE(member_ends[count - 1]);
      const auto last = sim.read_scan_node(*root, main_run, count - 1);
      HS_EXPECT_TRUE(last.base.member_end());
      uint8_t start = count - 2;
      while (start > 0 && !member_ends[start])
        --start;
      HS_EXPECT_TRUE(member_ends[start]);
      const auto first = sim.read_scan_node(*root, main_run, start);
      const auto code = sim.scan_group_record(*root, main_run).arc_unit_code;
      const float arc =
          Animation::detail::unit_arc(first.base.pos(), last.base.pos());
      HS_EXPECT_GT(arc, 0.0f);
      HS_EXPECT_GE(last.arc_units * Animation::detail::decode_arc_unit(code),
                   arc);
    }
    sim.advance(14.0f);
    sim.advance(1.0f);
    sim.compact_now();
    root = sim.block_by_slot(slot, generation);
    HS_EXPECT_TRUE(root);
    if (!root)
      return;
    bool observed = false;
    for (uint8_t r = root->retired_count; r < root->run_count; ++r) {
      const auto &run = sim.run_header(*root, r);
      if (run.is_dead() || run.owns_first() ||
          run.parent_run >= root->retired_count)
        continue;
      uint32_t birth;
      sim.read_plot_node(*root, r, 0u, birth);
      if (birth + sim.run_life_q8(*root, run.generation()) <
          sim.frame_start_q8())
        continue;
      HS_EXPECT_GE(run.parent_run, root->dropped_count);
      observed = true;
    }
    HS_EXPECT_TRUE(observed);
  }
}

/** @brief Compaction preserves the borrowed Scan origin while the first member is live. */
inline void test_compacted_steered_origin() {
  OwnedSim<TestSim> compacted;
  OwnedSim<TestSim> reference;
  BranchingParams p{};
  p.growth_mode = BranchGrowthMode::BURST;
  p.root_layout = BranchRootLayout::SCATTER;
  p.seeds = 1;
  p.stroke = BranchStroke::SCAN;
  p.subdivisions = 0;
  p.fork_depth = 0;
  p.growth_speed = 0.05f;
  p.fade_seconds = 0.05f;
  p.span_arc = 1.0f;
  p.interval_jitter = 0.0f;
  auto &sim = *compacted.sim;
  auto &ref = *reference.sim;
  for (auto *forest : {&sim, &ref}) {
    forest->set_scan_limits(2, 0);
    forest->regrow(p);
  }
  for (int frame = 1; frame <= 16; ++frame) {
    sim.advance(1.0f);
    ref.advance(1.0f);
    if (frame == 10 || frame == 16) {
      sim.compact_now();
      const auto *block = sim.first_block();
      HS_EXPECT_TRUE(block && block->retired_count == 1 &&
                     block->dropped_count == 0);
      if (!block || block->dropped_count != 0)
        return;
      const auto actual = sim.read_plot_node(*block, 0, 1);
      const auto expected = ref.read_plot_node(*ref.first_block(), 0, 1);
      HS_EXPECT_EQ(actual.oct_x, expected.oct_x);
      HS_EXPECT_EQ(actual.oct_y, expected.oct_y);
    }
  }
  const auto actual = sim.read_scan_node(*sim.first_block(), 1, 1);
  const auto expected = ref.read_scan_node(*ref.first_block(), 1, 1);
  HS_EXPECT_EQ(actual.arc_units, expected.arc_units);
  HS_EXPECT_EQ(actual.cap_az_i16, expected.cap_az_i16);
}

/** @brief Compaction retains the preceding Plot run through the first continuation edge. */
inline void test_compacted_steered_plot_origin() {
  OwnedSim<TestSim> owned;
  auto &sim = *owned.sim;
  BranchingParams params{};
  params.growth_mode = BranchGrowthMode::BURST;
  params.root_layout = BranchRootLayout::SINGLE;
  params.seeds = 1;
  params.stroke = BranchStroke::PLOT;
  params.subdivisions = 0;
  params.fork_depth = 0;
  params.growth_speed = 0.1f;
  params.fade_seconds = 0.05f;
  params.span_arc = 2.0f;
  params.interval_jitter = 0.0f;
  params.noise_type = BranchNoiseType::NONE;
  sim.regrow(params);

  const auto *root = sim.first_block();
  HS_EXPECT_TRUE(root && root->run_count > 1u);
  if (!root || root->run_count <= 1u)
    return;
  const uint16_t slot = root->slot;
  const uint8_t generation = sim.handle(slot).generation;
  bool retained = false;
  for (int frame = 0; frame < 256; ++frame) {
    sim.advance(1.0f);
    root = sim.block_by_slot(slot, generation);
    if (!root || !root->is_live())
      break;
    if (root->retired_count != 1u)
      continue;
    const auto &next = sim.run_header(*root, 1u);
    std::array<uint32_t, Animation::BRANCH_PLOT_RUN_NODES> births{};
    sim.decode_run_births(*root, 1u, births.data());
    const bool expired =
        next.node_count > 0u &&
        births.front() + sim.run_life_q8(*root, next.generation()) <
            sim.frame_start_q8();
    sim.compact_now();
    root = sim.block_by_slot(slot, generation);
    HS_EXPECT_TRUE(root);
    if (!root)
      return;
    HS_EXPECT_EQ(root->dropped_count, expired ? 1u : 0u);
    if (expired) {
      HS_EXPECT_TRUE(retained);
      return;
    }
    retained = true;
  }
  HS_EXPECT(false, "the second run never expired");
}

inline int run_branch_growth_tests() {
  hs_test::ModuleFixture fixture("branch_growth");
  HS_RUN(test_workbench_preset_capacity);
  HS_RUN(test_compacted_planned_origin);
  HS_RUN(test_compacted_steered_origin);
  HS_RUN(test_compacted_steered_plot_origin);
  HS_RUN(test_frozen_phase_commit);
  HS_RUN(test_failed_child_depth);
  HS_RUN(test_fractional_clock);
  HS_RUN(test_relay_root_requires_event_slot);
  HS_RUN(test_steered_chain_end_requires_event_slot);
  HS_RUN(test_planned_spawn_requires_event_slot);
  HS_RUN(test_late_chain_end_preserves_recycled_block);
  HS_RUN(test_late_planned_forks);
  HS_RUN(test_refused_fork_counts_nested_forks);
  HS_RUN(test_planned_fork_overflow_count);
  HS_RUN(test_apical_tip_limit_drops);
  HS_RUN(test_side_shoots_honor_tip_limit);
  HS_RUN(test_steered_side_shoots_reach_frame_end);
  HS_RUN(test_steered_side_shoots_are_not_scheduled);
  HS_RUN(test_octahedral_round_trip);
  HS_RUN(test_event_total_order);
  HS_RUN(test_fast_hops_accumulate_at_unit_precision);
  HS_RUN(test_planned_hops_match_child_starts);
  HS_RUN(test_steered_births_track_tip_time);
  HS_RUN(test_steered_continuation_birth_after_slowdown);
  HS_RUN(test_steered_speed_edit);
  HS_RUN(test_steered_continuation_stops_at_time_limit);
  HS_RUN(test_seeded_unit_stays_below_one);
  HS_RUN(test_noise_field_contracts);
  HS_RUN(test_tangent_flow_matches_gradient);
  HS_RUN(test_regrow_resets_noise_phase_mapping);
  HS_RUN(test_steered_frame_rate_invariance);
  HS_RUN(test_motifs_close_loop);
  HS_RUN(test_midpoint_fold_directions);
  HS_RUN(test_short_arc_interpolation);
  HS_RUN(test_short_scan_span);
  HS_RUN(test_root_layouts);
  HS_RUN(test_tropism_direction);
  HS_RUN(test_noise_steering_direction);
  HS_RUN(test_noise_midpoint_displacement);
  HS_RUN(test_modulated_fork_chance);
  HS_RUN(test_branch_fade_curves);
  HS_RUN(test_burst_respawn_uses_packed_fade_limit);
  HS_RUN(test_burst_respawn_tracks_fork_fade);
  HS_RUN(test_branch_init_caps_active_fade);
  HS_RUN(test_burst_wave_retirement);
  HS_RUN(test_relay_liveness);
  HS_RUN(test_clock_rebase);
  HS_RUN(test_continuous_refill_keeps_spawn_period);
  HS_RUN(test_growing_tip_keeps_run_during_fade_gap);
  HS_RUN(test_structural_commit_preserves_planned_births);
  HS_RUN(test_structural_commit_and_steered_reclaim);
  HS_RUN(test_overflow_drop_and_recovery);
  HS_RUN(test_scan_metadata_invariants);
  HS_RUN(test_scan_simplification_seals_member_ends);
  HS_RUN(test_scan_idle_frame_preserves_block_bytes);
  HS_RUN(test_steered_scan_early_stop_joins_apical_children);
  HS_RUN(test_steered_scan_limit_change_keeps_layout);
  HS_RUN(test_steered_scan_side_shoots_all_joined);
  HS_RUN(test_steered_scan_capped_joins_keep_apical_slots);
  HS_RUN(test_planned_scan_terminal_joins);
  HS_RUN(test_steered_scan_terminal_joins);
  HS_RUN(test_planned_scan_capped_joins_keep_apical_slots);
  HS_RUN(test_relay_stagger);
  HS_RUN(test_adaptive_subdivisions);
  HS_RUN(test_planned_scan_split_keeps_visible_endpoint);
  HS_RUN(test_endpoint_split_fan_and_pruning);
  HS_RUN(test_planned_scan_terminal_continuation_heading);
  HS_RUN(test_fork_count_released_when_root_retires);
  return fixture.result();
}

} // namespace branch_growth_tests
} // namespace hs_test
