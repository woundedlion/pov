/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Native soak of the ordered OpLeg sweep cycle through the real HankinSolids
 * frame loop.
 */
#pragma once

#include <cstdint>
#include <cstdio>
#include <map>
#include <set>

#include "core/memory.h"
#include "core/mesh/conway_graph.h"
#include "effects/HankinSolids.h"
#include "tests/conway_test_util.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "tests/pixel_test_util.h"

namespace hs_test {
namespace conway_soak_tests {

/** Soak render size. */
constexpr int SOAK_W = 96;
constexpr int SOAK_H = 20;

static_assert(!ConwayGraph::is_platonic(-1));
static_assert(!ConwayGraph::is_platonic(
    ConwayGraph::dual_platonic(ConwayGraph::TRUNCATED_TETRAHEDRON)));

/** Leg budget within which the ordered sweep cycle must have visited every
 * node. */
constexpr int SOAK_LEG_BOUND = [] {
  int legs = 0;
  for (int offset = 0; offset < ConwayGraph::NUM_NODES; ++offset) {
    const int node =
        (ConwayGraph::TETRAHEDRON + offset) % ConwayGraph::NUM_NODES;
    legs += ConwayGraph::hops(node, (node + 1) % ConwayGraph::NUM_NODES);
  }
  return legs;
}();

/** Two complete ordered tours, including every sweep-arrival revisit. */
constexpr int SOAK_LEGS = 2 * SOAK_LEG_BOUND;

/** Frame ceiling backstopping the leg bound. */
constexpr int SOAK_FRAME_CAP = SOAK_LEGS * ARRIVAL_FRAMES;

/** Per-leg minimum lit pixels in a sampled frame. */
constexpr int SOAK_MIN_LIT_PIXELS = SOAK_W * SOAK_H * 3 / 4;

/** Summed-channel floor per sampled frame: 1% of an all-white frame. */
constexpr uint64_t SOAK_MIN_FRAME_ENERGY =
    uint64_t{SOAK_W} * SOAK_H * 3 * 65535 / 100;

/**
 * @brief Runs the full-graph soak: real frame loop, every node visited, no
 *        traps, steady-state persistent arena.
 */
inline void test_full_graph_walk_soak(uint32_t seed) {
  reset_globals();
  hs::random().seed(seed);
  HS_CONTEXT("rng seed (visual variation)", seed);
  std::printf("  [soak] rng seed=%u (visual variation)\n", seed);

  HankinSolids<SOAK_W, SOAK_H> fx;
  fx.init();

  bool visited[ConwayGraph::NUM_NODES] = {};
  int visited_count = 0;
  const auto mark = [&](int node) {
    if (node >= 0 && node < ConwayGraph::NUM_NODES && !visited[node]) {
      visited[node] = true;
      ++visited_count;
    }
  };

  // Arrival state keys. A sweep arrival's work is fixed by (node, held seed).
  // A pass-through arrival also starts the next leg in the same frame, whose
  // seed fix depends on the seed held over the completed leg.
  std::map<uint32_t, size_t> post_offset;
  std::map<uint32_t, int> sweep_arrivals;
  std::set<uint32_t> transition_seen;

  int prev_node = HankinWalkProbe::node(fx);
  mark(prev_node);

  int legs = 0;
  int frames = 0;
  int legs_at_coverage = -1;
  int frames_at_coverage = -1;
  uint64_t render_energy = 0;
  // Dimmest sampled frame of the leg in flight; the sentinel distinguishes a
  // leg that got no sample from one that rendered a black frame.
  int leg_min_lit = SOAK_W * SOAK_H;
  uint64_t leg_min_energy = UINT64_MAX;
  size_t leg_hw = persistent_arena.get_high_water_mark();
  size_t leg_scratch_a_hw = scratch_arena_a.get_high_water_mark();
  size_t leg_scratch_b_hw = scratch_arena_b.get_high_water_mark();
  while (frames < SOAK_FRAME_CAP && legs < SOAK_LEGS) {
    const int leg_sid = HankinWalkProbe::seed_identity(fx);
    fx.draw_frame();
    fx.advance_display();
    ++frames;
    if (frames % 16 == 0) {
      const int lit = static_cast<int>(count_lit_region<SOAK_W, SOAK_H>(fx));
      const uint64_t frame_energy = hs_test::frame_energy<SOAK_W, SOAK_H>(fx);
      render_energy += frame_energy;
      if (lit < leg_min_lit)
        leg_min_lit = lit;
      if (frame_energy < leg_min_energy)
        leg_min_energy = frame_energy;
    }

    const int node = HankinWalkProbe::node(fx);
    if (node == prev_node)
      continue;

    // Leg completion: the post-arrival persistent offset must reproduce
    // exactly on every revisit of the arrival key.
    ++legs;
    HS_EXPECT_NE(leg_min_energy, UINT64_MAX);
    if (leg_min_energy != UINT64_MAX) {
      HS_EXPECT_GE(leg_min_lit, SOAK_MIN_LIT_PIXELS);
      HS_EXPECT_GE(leg_min_energy, SOAK_MIN_FRAME_ENERGY);
    }
    leg_min_lit = SOAK_W * SOAK_H;
    leg_min_energy = UINT64_MAX;
    const int departed_node = prev_node;
    prev_node = node;
    mark(node);
    const size_t before_hw = leg_hw;
    const size_t before_scratch_a_hw = leg_scratch_a_hw;
    const size_t before_scratch_b_hw = leg_scratch_b_hw;
    leg_hw = persistent_arena.get_high_water_mark();
    leg_scratch_a_hw = scratch_arena_a.get_high_water_mark();
    leg_scratch_b_hw = scratch_arena_b.get_high_water_mark();

    const int sid = HankinWalkProbe::seed_identity(fx);
    const bool sid_ok = ConwayGraph::is_platonic(sid);
    HS_EXPECT_TRUE(sid_ok);
    if (!sid_ok || node < 0 || node >= ConwayGraph::NUM_NODES ||
        departed_node < 0 || departed_node >= ConwayGraph::NUM_NODES)
      continue;

    const bool swept = node == HankinWalkProbe::dest(fx);
    const uint32_t start =
        swept ? 0u
              : 1u + static_cast<uint32_t>(HankinWalkProbe::cur_edge(fx)) * 8u +
                    static_cast<uint32_t>(leg_sid);
    static_assert(ConwayGraph::NUM_NODES <= 32);
    static_assert(ConwayGraph::TETRAHEDRON < 8 && ConwayGraph::CUBE < 8 &&
                  ConwayGraph::OCTAHEDRON < 8 &&
                  ConwayGraph::DODECAHEDRON < 8 &&
                  ConwayGraph::ICOSAHEDRON < 8);
    const uint32_t arrival_key = (start * 32u + node) * 8u + sid;
    if (swept)
      ++sweep_arrivals[arrival_key];

    // A repeated directed transition with the same arrival key cannot raise
    // arena peaks.
    const uint32_t transition_key = arrival_key * 32u + departed_node;
    if (transition_seen.count(transition_key)) {
      HS_EXPECT_EQ(leg_hw, before_hw);
      HS_EXPECT_EQ(leg_scratch_a_hw, before_scratch_a_hw);
      HS_EXPECT_EQ(leg_scratch_b_hw, before_scratch_b_hw);
    }
    transition_seen.insert(transition_key);

    const size_t off = persistent_arena.get_offset();
    const auto [it, first] = post_offset.emplace(arrival_key, off);
    if (!first) {
      if (off != it->second)
        std::printf("    [soak] persistent offset drift at '%s' (seed %d, "
                    "start %u): %zu -> %zu\n",
                    Solids::simple_registry[node].name, sid, start, it->second,
                    off);
      HS_EXPECT_EQ(off, it->second);
    }

    if (visited_count == ConwayGraph::NUM_NODES) {
      if (legs_at_coverage < 0) {
        legs_at_coverage = legs;
        frames_at_coverage = frames;
      }
    }
  }

  HS_EXPECT_EQ(visited_count, ConwayGraph::NUM_NODES);
  HS_EXPECT_EQ(legs, SOAK_LEGS);
  HS_EXPECT_FALSE(sweep_arrivals.empty());
  for (const auto &[key, count] : sweep_arrivals) {
    HS_CONTEXT("sweep arrival", key);
    HS_EXPECT_GE(count, 2);
  }
  HS_EXPECT_GT(legs_at_coverage, 0);
  HS_EXPECT_LE(legs_at_coverage, SOAK_LEG_BOUND);

  // The host persistent arena is over-provisioned; gate on the device figure.
  using Fx = HankinSolids<SOAK_W, SOAK_H>;
  HS_EXPECT_LE(persistent_arena.get_high_water_mark(),
               Fx::DEVICE_PERSISTENT_BYTES);

  std::printf(
      "  [soak] %d legs (%d frames) to full %d-node coverage; "
      "persistent hw=%zu/%zu scratch_a hw=%zu/%zu scratch_b hw=%zu/%zu "
      "sampled frame energy=%llu\n",
      legs_at_coverage, frames_at_coverage, ConwayGraph::NUM_NODES,
      persistent_arena.get_high_water_mark(), Fx::DEVICE_PERSISTENT_BYTES,
      scratch_arena_a.get_high_water_mark(), scratch_arena_a.get_capacity(),
      scratch_arena_b.get_high_water_mark(), scratch_arena_b.get_capacity(),
      static_cast<unsigned long long>(render_energy));
}

/** @brief Every solid receives one complete sweep per deterministic cycle. */
inline void test_ordered_sweep_cycle() {
  reset_globals();
  using Fx = HankinSolids<16, 8>;
  Fx fx;
  fx.init();
  int swept[ConwayGraph::NUM_NODES] = {};
  int completed = 0;
  for (int cycle = 0; cycle < 2; ++cycle) {
    for (int frame = 0; frame < Fx::FULL_CYCLE_FRAMES; ++frame) {
      const int before = HankinWalkProbe::hankin_cycle_frame(fx);
      fx.draw_frame();
      fx.advance_display();
      const int after = HankinWalkProbe::hankin_cycle_frame(fx);
      if (before == Fx::HANKIN_SWEEP_FRAMES && after == before + 1) {
        const int node = HankinWalkProbe::node(fx);
        HS_EXPECT_EQ(node, completed % ConwayGraph::NUM_NODES);
        ++completed;
        if (node >= 0 && node < ConwayGraph::NUM_NODES)
          ++swept[node];
      }
    }
    for (int node = 0; node < ConwayGraph::NUM_NODES; ++node)
      HS_EXPECT_EQ(swept[node], cycle + 1);
    HS_EXPECT_EQ(HankinWalkProbe::node(fx), ConwayGraph::TETRAHEDRON);
    HS_EXPECT_EQ(HankinWalkProbe::hankin_cycle_frame(fx), 0);
    HS_EXPECT_TRUE(HankinWalkProbe::pending_landing(fx) == nullptr);
  }
  std::printf("  [cycle] Hankin full cycle: %d frames\n",
              Fx::FULL_CYCLE_FRAMES);
}

/**
 * @brief The shipping show's arena peaks at the device resolution fit
 *        HankinSolids' device split.
 */
inline void test_show_cycle_fits_device_split() {
  reset_globals();
  using Fx = HankinSolids<288, 144>;
  Fx fx;
  fx.init();
  HS_EXPECT_LE(persistent_arena.get_high_water_mark(),
               Fx::DEVICE_PERSISTENT_BYTES);
  // Measured with room past the split so an overrun reports instead of
  // trapping.
  constexpr size_t MEASURE = 1024 * 1024;
  resplit_arenas(GLOBAL_ARENA_SIZE - 2 * MEASURE, MEASURE, MEASURE);
  int swept = 0;
  for (int frame = 0; frame < Fx::FULL_CYCLE_FRAMES; ++frame) {
    const int before = HankinWalkProbe::hankin_cycle_frame(fx);
    fx.draw_frame();
    fx.advance_display();
    if (before == Fx::HANKIN_SWEEP_FRAMES &&
        HankinWalkProbe::hankin_cycle_frame(fx) == before + 1)
      ++swept;
  }
  HS_EXPECT_EQ(swept, ConwayGraph::NUM_NODES);
  const size_t a_peak = scratch_arena_a.get_high_water_mark();
  const size_t b_peak = scratch_arena_b.get_high_water_mark();
  const size_t persistent_peak = persistent_arena.get_high_water_mark();
  std::printf("  [show] %d frames at 288x144: scratch_a hw=%zu/%zu "
              "scratch_b hw=%zu/%zu persistent hw=%zu/%zu\n",
              Fx::FULL_CYCLE_FRAMES, a_peak, Fx::SCRATCH_A_BYTES, b_peak,
              Fx::SCRATCH_B_BYTES, persistent_peak,
              Fx::DEVICE_PERSISTENT_BYTES);
  HS_EXPECT_LE(a_peak, Fx::SCRATCH_A_BYTES);
  HS_EXPECT_LE(b_peak, Fx::SCRATCH_B_BYTES);
  HS_EXPECT_LE(persistent_peak, Fx::DEVICE_PERSISTENT_BYTES);
}

// ---------------------------------------------------------------------------
// Runner
// ---------------------------------------------------------------------------

/**
 * @brief Runs the OpLeg sweep-cycle soak.
 * @return The module's failure count.
 */
inline int run_conway_soak_tests() {
  hs_test::ModuleFixture fixture("conway_soak");
  HS_RUN(test_ordered_sweep_cycle);
  HS_RUN(test_show_cycle_fits_device_split);
  for (uint32_t seed : {1337u, 42u})
    HS_RUN(test_full_graph_walk_soak, seed);
  return fixture.result();
}

} // namespace conway_soak_tests
} // namespace hs_test
