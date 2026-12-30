/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Scan stroke packing and branch joins. */

#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>

#include "tests/branch_configs.h"
#include "tests/branch_growth/fixture.h"
#include "tests/test_harness.h"

namespace hs_test::branch_growth_tests {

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

} // namespace hs_test::branch_growth_tests
