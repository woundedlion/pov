/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Branch growth simulations and block lookups. */

#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

#include "core/animation/branch_growth.h"
#include "effects/ForkFest.h"

namespace hs_test::branch_growth_tests {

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

/** @brief Finds the first active tip still growing.
 * @param sim Simulation to inspect.
 * @return Borrowed tip or null if none is growing. */
inline const BranchTip *first_growing_tip(const TestSim &sim) {
  for (const BranchTip &tip : sim.tip_pool())
    if (tip.active() && tip.growing())
      return &tip;
  return nullptr;
}

/**
 * @tparam SimT Simulation type.
 * @param sim Simulation to inspect.
 * @param tip Tip with a valid block slot.
 * @return Live block in the tip's slot, or null.
 */
template <typename SimT>
inline const BranchBlockHeader *tip_block(const SimT &sim,
                                          const BranchTip &tip) {
  return sim.block_by_slot(tip.block_slot,
                           sim.handle(tip.block_slot).generation);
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

} // namespace hs_test::branch_growth_tests
