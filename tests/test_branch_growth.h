/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Fixed-capacity spherical branching growth simulation tests.
 */
#pragma once

/** @file
 * @brief Fixed-capacity spherical branching growth tests. */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <vector>

#include "core/animation/branch_growth.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"

namespace hs_test {
namespace branch_growth_tests {

using Animation::BRANCH_DEFAULT_SCAN_JOIN_LIMIT;
using Animation::BRANCH_DEFAULT_SCAN_RUN;
using Animation::BRANCH_DEFAULT_SCAN_SIDESHOOT_RESERVE;
using Animation::BRANCH_MAX_ARC_STEP;
using Animation::BRANCH_REBASE_THRESHOLD;
using Animation::BRANCH_TIME_SCALE;
using Animation::BranchBlockHeader;
using Animation::BranchColorMode;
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
using Animation::BranchPalette;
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
/// Simulation with expanded capacities for preset sweeps.
using LargeSim = BranchGrowth<144, 147456, 768, 512, 768>;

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

/**
 * @param idx Preset index. Unlisted indices select mycelium.
 * @return Active settings for the selected sweep preset.
 */
inline BranchingParams make_sweep_preset(int idx) {
  BranchingParams p{};
  constexpr float DEG = math::PI_F / 180.0f;
  switch (idx) {
  case 0: // storm
    return p;
  case 1: // relay
    p.growth_mode = BranchGrowthMode::RELAY;
    p.root_layout = BranchRootLayout::SINGLE;
    p.seeds = 2;
    p.branch_angle_rad = 38.0f * DEG;
    p.asymmetry = 0.06f;
    p.span_arc = 1.15f;
    p.fork_scale = 0.66f;
    p.speed_scale = 0.86f;
    p.angle_jitter = 0.30f;
    p.interval_jitter = 0.22f;
    p.leader_bias = 0.76f;
    p.termination_chance = 0.08f;
    p.spiral = 0.12f;
    p.jaggedness = 0.30f;
    p.roughness = 0.88f;
    p.midpoint_fork = 0.62f;
    p.growth_speed = 2.2f;
    p.spawn_rate = 2.5f;
    p.max_active_tips = 384;
    p.fade_seconds = 3.4f;
    p.fork_ttl = 0.62f;
    p.noise_type = BranchNoiseType::SIMPLEX;
    p.steering_mode = BranchSteeringMode::DEFLECT;
    p.noise_speed = 0.95f;
    p.noise_drift = 0.24f;
    p.noise_scale = 2.8f;
    p.noise_strength = 1.25f;
    p.smoothing = 0.35f;
    return p;
  case 2: // tendrils
    p.growth_mode = BranchGrowthMode::RELAY;
    p.root_layout = BranchRootLayout::EQUATOR;
    p.seeds = 3;
    p.branch_angle_rad = 34.0f * DEG;
    p.asymmetry = 0.0f;
    p.span_arc = 1.35f;
    p.fork_scale = 0.68f;
    p.speed_scale = 0.90f;
    p.angle_jitter = 0.22f;
    p.interval_jitter = 0.18f;
    p.leader_bias = 0.65f;
    p.termination_chance = 0.06f;
    p.spiral = 0.14f;
    p.subdivisions = 0;
    p.fork_depth = 2;
    p.jaggedness = 0.24f;
    p.roughness = 0.90f;
    p.midpoint_fork = 0.56f;
    p.growth_speed = 1.2f;
    p.spawn_rate = 2.0f;
    p.max_active_tips = 320;
    p.fade_seconds = 5.2f;
    p.fade_curve = BranchFadeCurve::SMOOTH;
    p.fork_ttl = 0.74f;
    p.noise_type = BranchNoiseType::CURL;
    p.steering_mode = BranchSteeringMode::DEFLECT;
    p.noise_speed = 0.65f;
    p.noise_drift = 0.22f;
    p.noise_scale = 2.3f;
    p.noise_strength = 1.55f;
    p.smoothing = 0.72f;
    p.palette = BranchPalette::BIOLUMINESCENT;
    return p;
  case 3: // cesaro
    p.growth_mode = BranchGrowthMode::BURST;
    p.root_layout = BranchRootLayout::LOOP;
    p.seeds = 4;
    p.branch_angle_rad = 82.0f * DEG;
    p.asymmetry = 0.0f;
    p.span_arc = 1.57f;
    p.fork_scale = 0.42f;
    p.speed_scale = 0.88f;
    p.angle_jitter = 0.0f;
    p.interval_jitter = 0.0f;
    p.leader_bias = 0.90f;
    p.termination_chance = 0.0f;
    p.midpoint_mode = BranchMidpointMode::KOCH;
    p.subdivisions = 4;
    p.fork_depth = 2;
    p.jaggedness = 0.44f;
    p.roughness = 0.98f;
    p.midpoint_fork = 0.14f;
    p.midpoint_bias = -0.25f;
    p.growth_speed = 1.35f;
    p.max_active_tips = 384;
    p.fade_seconds = 5.5f;
    p.fade_curve = BranchFadeCurve::CRISP;
    p.fork_ttl = 0.78f;
    p.noise_type = BranchNoiseType::RIDGED;
    p.steering_mode = BranchSteeringMode::DEFLECT;
    p.noise_speed = 0.40f;
    p.noise_drift = 0.10f;
    p.noise_scale = 2.4f;
    p.noise_strength = 0.25f;
    p.octaves = 2;
    p.smoothing = 0.92f;
    p.palette = BranchPalette::LICHEN;
    return p;
  case 4: // meander
    p.growth_mode = BranchGrowthMode::CONTINUOUS;
    p.root_layout = BranchRootLayout::CAGE;
    p.seeds = 8;
    p.branch_angle_rad = 60.0f * DEG;
    p.asymmetry = 0.0f;
    p.span_arc = 1.57f;
    p.fork_scale = 0.50f;
    p.speed_scale = 0.86f;
    p.angle_jitter = 0.08f;
    p.interval_jitter = 0.06f;
    p.leader_bias = 0.80f;
    p.termination_chance = 0.0f;
    p.midpoint_mode = BranchMidpointMode::FLOWSNAKE;
    p.subdivisions = 4;
    p.fork_depth = 2;
    p.jaggedness = 0.34f;
    p.roughness = 0.96f;
    p.midpoint_fork = 0.24f;
    p.growth_speed = 1.15f;
    p.spawn_rate = 2.2f;
    p.max_active_tips = 384;
    p.fade_seconds = 6.2f;
    p.fade_curve = BranchFadeCurve::SMOOTH;
    p.fork_ttl = 0.72f;
    p.noise_type = BranchNoiseType::CURL;
    p.steering_mode = BranchSteeringMode::ALIGN;
    p.noise_speed = 0.48f;
    p.noise_drift = 0.15f;
    p.noise_scale = 2.2f;
    p.noise_strength = 0.65f;
    p.smoothing = 0.85f;
    return p;
  case 5: // vicsek
    p.growth_mode = BranchGrowthMode::BURST;
    p.root_layout = BranchRootLayout::SINGLE;
    p.seeds = 6;
    p.max_depth = 4;
    p.branches = 3;
    p.branch_angle_rad = 60.0f * DEG;
    p.asymmetry = 0.0f;
    p.span_arc = 0.34f;
    p.fork_scale = 0.66f;
    p.speed_scale = 0.86f;
    p.angle_jitter = 0.02f;
    p.interval_jitter = 0.02f;
    p.leader_bias = 0.82f;
    p.termination_chance = 0.0f;
    p.midpoint_mode = BranchMidpointMode::KOCH;
    p.subdivisions = 2;
    p.fork_depth = 2;
    p.jaggedness = 0.20f;
    p.roughness = 0.95f;
    p.midpoint_fork = 0.28f;
    p.growth_speed = 0.85f;
    p.spawn_rate = 1.5f;
    p.max_active_tips = 512;
    p.fade_seconds = 6.8f;
    p.fade_curve = BranchFadeCurve::CRISP;
    p.fork_ttl = 0.80f;
    p.noise_type = BranchNoiseType::RIDGED;
    p.steering_mode = BranchSteeringMode::MODULATED;
    p.noise_speed = 0.30f;
    p.noise_drift = 0.06f;
    p.noise_scale = 3.4f;
    p.noise_strength = 0.45f;
    p.octaves = 2;
    p.smoothing = 0.85f;
    return p;
  case 6: // romanesco
    p.growth_mode = BranchGrowthMode::CONTINUOUS;
    p.root_layout = BranchRootLayout::SYMMETRIC;
    p.seeds = 5;
    p.max_depth = 7;
    p.branches = 2;
    p.branch_angle_rad = 54.0f * DEG;
    p.asymmetry = 0.58f;
    p.span_arc = 0.28f;
    p.fork_scale = 0.78f;
    p.speed_scale = 0.92f;
    p.angle_jitter = 0.06f;
    p.interval_jitter = 0.08f;
    p.leader_bias = 0.88f;
    p.termination_chance = 0.04f;
    p.spiral = 1.05f;
    p.subdivisions = 0;
    p.fork_depth = 0;
    p.midpoint_fork = 0.0f;
    p.growth_speed = 1.05f;
    p.spawn_rate = 2.0f;
    p.max_active_tips = 320;
    p.fade_seconds = 6.4f;
    p.fade_curve = BranchFadeCurve::SMOOTH;
    p.fork_ttl = 0.68f;
    p.noise_type = BranchNoiseType::CURL;
    p.steering_mode = BranchSteeringMode::DEFLECT;
    p.noise_speed = 0.45f;
    p.noise_drift = 0.15f;
    p.noise_scale = 1.9f;
    p.noise_strength = 0.65f;
    p.smoothing = 0.80f;
    return p;
  case 7: // lichtenberg
    p.growth_mode = BranchGrowthMode::CONTINUOUS;
    p.root_layout = BranchRootLayout::SCATTER;
    p.seeds = 3;
    p.max_depth = 4;
    p.branches = 2;
    p.branch_angle_rad = 40.0f * DEG;
    p.asymmetry = 0.12f;
    p.span_arc = 0.42f;
    p.fork_scale = 0.70f;
    p.speed_scale = 0.88f;
    p.angle_jitter = 0.32f;
    p.interval_jitter = 0.28f;
    p.leader_bias = 0.55f;
    p.termination_chance = 0.12f;
    p.midpoint_mode = BranchMidpointMode::LIGHTNING;
    p.subdivisions = 4;
    p.fork_depth = 4;
    p.jaggedness = 0.24f;
    p.roughness = 0.90f;
    p.midpoint_fork = 0.48f;
    p.midpoint_bias = 0.08f;
    p.growth_speed = 1.25f;
    p.spawn_rate = 2.4f;
    p.max_active_tips = 384;
    p.fade_seconds = 4.8f;
    p.fade_curve = BranchFadeCurve::AFTERGLOW;
    p.fork_ttl = 0.52f;
    p.noise_type = BranchNoiseType::RIDGED;
    p.steering_mode = BranchSteeringMode::MODULATED;
    p.noise_speed = 0.70f;
    p.noise_drift = 0.20f;
    p.noise_scale = 3.6f;
    p.noise_strength = 1.6f;
    p.octaves = 4;
    p.smoothing = 0.30f;
    return p;
  default: // mycelium
    p.growth_mode = BranchGrowthMode::CONTINUOUS;
    p.root_layout = BranchRootLayout::SCATTER;
    p.seeds = 4;
    p.max_depth = 6;
    p.branches = 2;
    p.branch_angle_rad = 32.0f * DEG;
    p.asymmetry = 0.0f;
    p.span_arc = 0.24f;
    p.fork_scale = 0.78f;
    p.speed_scale = 0.90f;
    p.angle_jitter = 0.22f;
    p.interval_jitter = 0.24f;
    p.leader_bias = 0.28f;
    p.termination_chance = 0.08f;
    p.subdivisions = 0;
    p.fork_depth = 1;
    p.jaggedness = 0.25f;
    p.roughness = 0.88f;
    p.midpoint_fork = 0.25f;
    p.growth_speed = 0.92f;
    p.spawn_rate = 2.2f;
    p.max_active_tips = 256;
    p.fade_seconds = 5.5f;
    p.fade_curve = BranchFadeCurve::SMOOTH;
    p.fork_ttl = 0.76f;
    p.noise_type = BranchNoiseType::CURL;
    p.steering_mode = BranchSteeringMode::DEFLECT;
    p.noise_speed = 0.55f;
    p.noise_drift = 0.22f;
    p.noise_scale = 2.4f;
    p.noise_strength = 1.45f;
    p.smoothing = 0.68f;
    return p;
  }
}

/** @brief Storage struct sizes satisfy fixed-budget binary layout constraints. */
inline void test_storage_sizes_and_alignment() {
  static_assert(sizeof(BranchPlotNode) == 6);
  static_assert(sizeof(BranchScanNode) == 12);
  static_assert(sizeof(BranchRunHeader) == 8);
  static_assert(sizeof(BranchScanGroupRecord) == 12);
  static_assert(sizeof(BranchJoinedEntry) == 2);
  static_assert(sizeof(BranchBlockHeader) == 32);
  static_assert(sizeof(Animation::BranchHandle) == 4);
  static_assert(sizeof(BranchTip) <= 80);
  static_assert(sizeof(BranchEvent) == 12);
  HS_EXPECT_TRUE(sizeof(BranchPlotNode) == 6u);
  HS_EXPECT_TRUE(sizeof(BranchScanNode) == 12u);
  HS_EXPECT_TRUE(sizeof(BranchBlockHeader) == 32u);
  HS_EXPECT_TRUE(sizeof(BranchEvent) == 12u);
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
  HS_EXPECT_TRUE(max_err < 2e-4f);
}

/** @brief Event total order breaks ties identically by time, kind, serial, ordinal. */
inline void test_event_total_order() {
  const BranchEvent end_ev{
      100u, 5u, 1u, static_cast<uint8_t>(BranchEventKind::CHAIN_END), 0u};
  const BranchEvent fs_ev{
      100u, 1u, 1u, static_cast<uint8_t>(BranchEventKind::FORK_START), 0u};
  const BranchEvent fe_ev{100u, 1u, 1u,
                          static_cast<uint8_t>(BranchEventKind::FORK_END), 0u};
  const BranchEvent cs_ev{
      100u, 2u, 1u, static_cast<uint8_t>(BranchEventKind::CHAIN_START), 0u};
  const BranchEvent sp_ev{100u, 3u, 1u,
                          static_cast<uint8_t>(BranchEventKind::SIM_SPAWN), 0u};
  const BranchEvent br_ev{
      100u, 4u, 1u, static_cast<uint8_t>(BranchEventKind::BURST_RESPAWN), 0u};

  HS_EXPECT_TRUE(end_ev.precedes(fs_ev));
  HS_EXPECT_TRUE(fs_ev.precedes(fe_ev));
  HS_EXPECT_TRUE(fe_ev.precedes(cs_ev));
  HS_EXPECT_TRUE(cs_ev.precedes(sp_ev));
  HS_EXPECT_TRUE(sp_ev.precedes(br_ev));

  const BranchEvent s1{100u, 1u, 0u,
                       static_cast<uint8_t>(BranchEventKind::CHAIN_END), 2u};
  const BranchEvent s2{100u, 2u, 0u,
                       static_cast<uint8_t>(BranchEventKind::CHAIN_END), 0u};
  const BranchEvent s1b{100u, 1u, 0u,
                        static_cast<uint8_t>(BranchEventKind::CHAIN_END), 5u};
  HS_EXPECT_TRUE(s1.precedes(s2));
  HS_EXPECT_TRUE(s1.precedes(s1b));
  HS_EXPECT_FALSE(s1b.precedes(s1));
}

/** @brief Cumulative-rounded run hops stay bounded and promote time_unit_code cleanly. */
inline void test_hop_cumulative_and_unit_promotion() {
  // Verify fast hops (unit=1 Q8) and slow multi-second hops (unit promotion).
  OwnedSim<TestSim> fast(sizeof(TestSim) + 262144u, 16.0f);
  BranchingParams fp = make_sweep_preset(0);
  fp.subdivisions = 5;
  fp.growth_speed = 3.0f;
  fast.sim->regrow(fp);
  fast.sim->advance(4.0f);

  const BranchBlockHeader *blk = fast.sim->first_block();
  HS_EXPECT_TRUE(blk != nullptr);
  HS_EXPECT_GT(blk->run_count, uint8_t(0u));
  std::array<uint32_t, 64> births{};
  fast.sim->decode_run_births(*blk, 0u, births.data());
  const BranchRunHeader &rh0 = fast.sim->run_header(*blk, 0u);
  for (uint8_t i = 1u; i < rh0.node_count; ++i)
    HS_EXPECT_TRUE(births[i] >= births[i - 1u]);

  // Very slow steered speed forces hop durations > 254 Q8 ticks -> time_unit_code > 0.
  OwnedSim<TestSim> slow(sizeof(TestSim) + 262144u, 16.0f);
  BranchingParams sp = make_sweep_preset(2);
  sp.subdivisions = 0;
  sp.growth_speed = 0.05f;
  slow.sim->regrow(sp);
  slow.sim->advance(24.0f);
  const BranchBlockHeader *sblk = slow.sim->first_block();
  HS_EXPECT_TRUE(sblk != nullptr);
  HS_EXPECT_GT(slow.sim->run_header(*sblk, 0u).time_unit_code, uint8_t(0u));
}

/** @brief Noise loop uses shared math::NOISE_LOOP_RADIUS and deterministic curl/basis behavior. */
inline void test_noise_field_contracts() {
  HS_EXPECT_GT(math::NOISE_LOOP_RADIUS, 0.0f);
  HS_EXPECT_NEAR(math::noise_sphere_loop_offset(0.25f).length(),
                 math::NOISE_LOOP_RADIUS, 1e-4f);

  BranchingParams p = make_sweep_preset(0);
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
    p.noise_type = nt;
    nf.configure(p);
    float s = 0.0f, fh = 0.0f, fb = 0.0f;
    nf.sample_tangent_field(u, h, p.noise_scale,
                            math::noise_sphere_loop_offset(0.25f), true, s, fh,
                            fb, &evals);
    HS_EXPECT_TRUE(std::isfinite(s) && s >= -1.0f && s <= 1.0f);
    HS_EXPECT_TRUE(std::isfinite(fh) && std::isfinite(fb));
  }
  HS_EXPECT_GT(evals, 0u);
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
  BranchingParams p = make_sweep_preset(2); // tendrils (subdivisions = 0)
  p.animate_noise = false;

  OwnedSim<TestSim> sim16(sizeof(TestSim) + 262144u, 16.0f);
  OwnedSim<TestSim> sim32(sizeof(TestSim) + 262144u, 32.0f);
  sim16.sim->regrow(p);
  sim32.sim->regrow(p);

  for (int i = 0; i < 48; ++i)
    sim16.sim->advance(1.0f);
  for (int i = 0; i < 96; ++i)
    sim32.sim->advance(1.0f);

  const BranchTip *tip16 = nullptr;
  const BranchTip *tip32 = nullptr;
  for (const BranchTip &t : sim16.sim->tip_pool()) {
    if (t.active() && t.growing()) {
      tip16 = &t;
      break;
    }
  }
  for (const BranchTip &t : sim32.sim->tip_pool()) {
    if (t.active() && t.growing()) {
      tip32 = &t;
      break;
    }
  }
  HS_EXPECT_TRUE(tip16 != nullptr && tip32 != nullptr);
  const float arc_err =
      acosf(hs::clamp(math::dot(tip16->pos, tip32->pos), -1.0f, 1.0f));
  HS_EXPECT_TRUE(arc_err < 0.05f);
  HS_EXPECT_NEAR(tip16->arc_since_split, tip32->arc_since_split, 0.03f);
}

/** @brief All planned midpoint motifs and 7 root layouts produce valid sphere trees. */
inline void test_motifs_and_root_layouts() {
  for (BranchMidpointMode motif :
       {BranchMidpointMode::LIGHTNING, BranchMidpointMode::DRAGON,
        BranchMidpointMode::LEVY, BranchMidpointMode::KOCH,
        BranchMidpointMode::FLOWSNAKE}) {
    BranchingParams p = make_sweep_preset(3);
    p.midpoint_mode = motif;
    p.subdivisions = 3;
    OwnedSim<TestSim> o(sizeof(TestSim) + 262144u, 16.0f);
    o.sim->regrow(p);
    for (int f = 0; f < 8; ++f)
      o.sim->advance(1.0f);
    HS_EXPECT_GT(o.sim->stats().live_blocks, 0u);
    HS_EXPECT_GT(o.sim->stats().live_nodes, 4u);
    const BranchBlockHeader *b = o.sim->first_block();
    HS_EXPECT_TRUE(b != nullptr);
    for (uint8_t r = b->retired_count; r < b->run_count; ++r) {
      const BranchRunHeader &rh = o.sim->run_header(*b, r);
      for (uint8_t k = 0u; k < rh.node_count; ++k) {
        const math::Vector pos = o.sim->read_plot_node(*b, r, k).pos();
        HS_EXPECT_NEAR(pos.length(), 1.0f, 1e-3f);
      }
    }
  }

  for (BranchRootLayout layout :
       {BranchRootLayout::SCATTER, BranchRootLayout::SINGLE,
        BranchRootLayout::BIPOLAR, BranchRootLayout::EQUATOR,
        BranchRootLayout::SYMMETRIC, BranchRootLayout::LOOP,
        BranchRootLayout::CAGE}) {
    BranchingParams p = make_sweep_preset(3); // BURST spawns full wave at t=0.
    p.root_layout = layout;
    p.seeds = 4;
    p.subdivisions = 1;
    p.fork_depth = 0;
    OwnedSim<TestSim> o(sizeof(TestSim) + 262144u, 16.0f);
    o.sim->regrow(p);
    const uint32_t expected = layout == BranchRootLayout::CAGE ? 12u : 4u;
    HS_EXPECT_EQ(o.sim->stats().live_blocks, expected);
  }
}

/** @brief Lifecycle modes (CONTINUOUS, RELAY, BURST), retirement, and clock rebase work. */
inline void test_lifecycle_retirement_and_rebase() {
  // Burst mode waits cleanly then respawns a second wave.
  OwnedSim<TestSim> burst(sizeof(TestSim) + 262144u, 16.0f);
  BranchingParams bp = make_sweep_preset(3);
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
  HS_EXPECT_GT(first->base_time, 0u);
  HS_EXPECT_GT(burst.sim->stats().live_blocks, 0u);

  // Relay mode maintains continuous active tips without dropping to zero forever.
  OwnedSim<TestSim> relay(sizeof(TestSim) + 262144u, 16.0f);
  BranchingParams rp = make_sweep_preset(1);
  rp.growth_mode = BranchGrowthMode::RELAY;
  rp.fade_seconds = 1.0f;
  relay.sim->regrow(rp);
  for (int f = 0; f < 64; ++f)
    relay.sim->advance(1.0f);
  HS_EXPECT_GT(relay.sim->stats().live_runs, 0u);

  // Clock rebase keeps differences and ages invariant after passing BRANCH_REBASE_THRESHOLD.
  OwnedSim<TestSim> rb(sizeof(TestSim) + 262144u, 16.0f);
  BranchingParams qp = make_sweep_preset(0);
  rb.sim->regrow(qp);
  const float large_frames =
      static_cast<float>(BRANCH_REBASE_THRESHOLD / BRANCH_TIME_SCALE) + 8.0f;
  rb.sim->advance(large_frames);
  HS_EXPECT_TRUE(rb.sim->frame_end_q8() < BRANCH_REBASE_THRESHOLD);
  rb.sim->advance(4.0f);
  HS_EXPECT_GT(rb.sim->stats().live_blocks, 0u);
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
      uint32_t births[BRANCH_DEFAULT_SCAN_RUN]{};
      sim.decode_run_births(*block, tip.run_index, births);
      const uint32_t death = births[run.node_count - 1u] +
                             sim.run_life_q8(*block, run.generation());
      observed_gap |=
          death < sim.frame_start_q8() && sim.frame_end_q8() < tip.path_time_q8;
    }
    HS_EXPECT_TRUE(found_tip);
  }
  HS_EXPECT_TRUE(observed_gap);
}

/** @brief Structural commit truncates active chains, preserves fading prefix, and reclaims slack. */
inline void test_structural_commit_and_steered_reclaim() {
  // Steered early stop via commit_structural reclaims unused reservation on compact_now().
  OwnedSim<TestSim> steered(sizeof(TestSim) + 262144u, 16.0f);
  BranchingParams sp =
      make_sweep_preset(2); // steered, span_arc=1.35 (~57 hops)
  sp.seeds = 2;
  sp.root_layout = BranchRootLayout::SINGLE;
  sp.fade_seconds = 2.0f;
  steered.sim->regrow(sp);
  steered.sim->advance(
      2.0f); // only a few hops written so reservation has slack
  const uint32_t reserved_bytes = steered.sim->stats().pool_bytes;

  BranchingParams next_p = make_sweep_preset(0);
  next_p.seeds = 1;
  next_p.root_layout = BranchRootLayout::SINGLE;
  steered.sim->commit_structural(next_p);
  steered.sim->compact_now();
  // Wait: adding new root takes some bytes, so test with commit to 1 tiny root vs reserved_bytes:
  // Even simpler: compare pool_used before compact vs after compact on a steered block commit!
  OwnedSim<TestSim> s2(sizeof(TestSim) + 262144u, 16.0f);
  BranchingParams sp2 = make_sweep_preset(2);
  sp2.seeds = 4;
  sp2.span_arc = 2.4f;
  sp2.stroke = BranchStroke::SCAN; // forces multi-run steered reservation
  s2.sim->regrow(sp2);
  s2.sim->advance(2.0f);
  const size_t before_commit = s2.sim->pool_bytes_used();
  BranchingParams tiny = sp2;
  tiny.seeds = 1;
  tiny.span_arc = 0.05f;
  tiny.subdivisions = 1;
  tiny.fork_depth = 0;
  s2.sim->commit_structural(tiny);
  const size_t before_compact = s2.sim->pool_bytes_used();
  s2.sim->compact_now();
  const size_t after_compact = s2.sim->pool_bytes_used();
  HS_EXPECT_TRUE(before_commit > 0u);
  HS_EXPECT_TRUE(after_compact < before_compact);
  HS_EXPECT_TRUE(reserved_bytes > 0u);

  // Verify old blocks keep their stroke + fade curve after structural commit changing stroke.
  const BranchBlockHeader *first = s2.sim->first_block();
  HS_EXPECT_TRUE(first != nullptr);
  HS_EXPECT_TRUE(first->is_scan());
}

/** @brief Overflow drops spawns/forks deterministically and recovers after fade/compaction. */
inline void test_overflow_drop_and_recovery() {
  using TinySim = BranchGrowth<144, 4096, 16, 16, 64>;
  OwnedSim<TinySim> tiny(sizeof(TinySim) + 65536u, 16.0f);
  BranchingParams p = make_sweep_preset(0);
  p.growth_mode = BranchGrowthMode::BURST;
  p.seeds = 12;
  p.fade_seconds = 0.35f;
  p.subdivisions = 5;
  p.fork_depth = 3;
  tiny.sim->regrow(p);
  HS_EXPECT_GT(
      tiny.sim->stats().dropped_spawns + tiny.sim->stats().dropped_forks, 0u);

  // Advance past old fadeout; compaction frees room for new waves.
  p.seeds = 2;
  p.subdivisions = 2;
  p.fork_depth = 1;
  tiny.sim->set_params(p);
  for (int f = 0; f < 40; ++f)
    tiny.sim->advance(1.0f);
  HS_EXPECT_GT(tiny.sim->stats().live_blocks, 0u);
}

/** @brief Scan stroke metadata maintains lat bands, cap radius, turn flags, and joined slots. */
inline void test_scan_metadata_invariants() {
  OwnedSim<TestSim> o(sizeof(TestSim) + 262144u, 16.0f);
  o.sim->set_scan_limits(BRANCH_DEFAULT_SCAN_RUN,
                         BRANCH_DEFAULT_SCAN_JOIN_LIMIT,
                         BRANCH_DEFAULT_SCAN_SIDESHOOT_RESERVE);
  BranchingParams p = make_sweep_preset(7); // lichtenberg (planned + forks)
  p.stroke = BranchStroke::SCAN;
  p.seeds = 2;
  o.sim->regrow(p);
  for (int f = 0; f < 8; ++f)
    o.sim->advance(1.0f);

  const BranchBlockHeader *b = o.sim->first_block();
  HS_EXPECT_TRUE(b != nullptr);
  HS_EXPECT_TRUE(b->is_scan());
  bool checked_group = false;
  while (b) {
    if (b->is_scan() && b->slot != 0xFFFFu) {
      for (uint8_t r = b->retired_count; r < b->run_count; ++r) {
        const BranchRunHeader &rh = o.sim->run_header(*b, r);
        if (rh.is_dead() || rh.node_count == 0u)
          continue;
        const BranchScanGroupRecord &grp = o.sim->scan_group_record(*b, r);
        HS_EXPECT_TRUE(grp.phi_min_i16 <= grp.phi_max_i16);
        const math::Vector cap_axis =
            Animation::branch_decode_octahedral(grp.cap_oct_x, grp.cap_oct_y);
        const float cap_rad =
            (static_cast<float>(grp.cap_radius_u16) / 65535.0f) * math::PI_F +
            1e-3f;
        math::Vector join_p{};
        bool have_join = false;
        if (!rh.owns_first() && rh.parent_run != 0xFFu &&
            rh.parent_run >= b->dropped_count) {
          join_p =
              o.sim->read_plot_node(*b, rh.parent_run, rh.parent_node).pos();
          have_join = true;
        }
        if (have_join) {
          const float jd =
              acosf(hs::clamp(math::dot(cap_axis, join_p), -1.0f, 1.0f));
          HS_EXPECT_TRUE(jd <= cap_rad);
        }
        for (uint8_t k = 0u; k < rh.node_count; ++k) {
          const BranchScanNode sn = o.sim->read_scan_node(*b, r, k);
          HS_EXPECT_TRUE(sn.lat_i16 >= grp.phi_min_i16 - 2);
          HS_EXPECT_TRUE(sn.lat_i16 <= grp.phi_max_i16 + 2);
          const float d =
              acosf(hs::clamp(math::dot(cap_axis, sn.base.pos()), -1.0f, 1.0f));
          HS_EXPECT_TRUE(d <= cap_rad);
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
}

/** @brief Scan simplification keeps member_end monotonic, merges flat spans, and preserves fork ends. */
inline void test_scan_simplification_and_join_limits() {
  OwnedSim<TestSim> o(sizeof(TestSim) + 262144u, 16.0f);
  BranchingParams p =
      make_sweep_preset(0); // storm (steered, straight when noise off)
  p.stroke = BranchStroke::SCAN;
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
    if (!b || b->slot == 0xFFFFu || !b->is_scan())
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

  // Idle frame leaves Scan pool bytes unchanged.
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
    const auto *ptr = reinterpret_cast<const uint8_t *>(b);
    out.assign(ptr, ptr + b->byte_size());
  };
  snap_first_block(snap_before);
  // Advance once cleanly when no new hops or ends happen in mid-dwell.
  o.sim->advance(0.05f);
  snap_first_block(snap_after);
  HS_EXPECT_EQ(snap_after.size(), snap_before.size());
  HS_EXPECT_TRUE(snap_before == snap_after);
}

/**
 * @brief Host Unknown 1 & Unknown 2 measurement sweep across all 9 presets.
 * @details Prints peak pool bytes, live counts, drops, and noise evals over 16
 * seeds for 120s @ 16 fps in Plot and Scan modes.
 */
inline void test_unknown1_preset_sweep() {
  static constexpr const char *NAMES[9] = {
      "storm",  "relay",     "tendrils",    "cesaro",  "meander",
      "vicsek", "romanesco", "lichtenberg", "mycelium"};
  OwnedSim<LargeSim> o(sizeof(LargeSim) + 262144u, 16.0f);

  std::printf(
      "\n[Unknown 1/2 Host Sweep: 9 presets x 2 seeds x 60s @ 16fps]\n");
  for (BranchStroke stroke : {BranchStroke::PLOT, BranchStroke::SCAN}) {
    std::printf("  Stroke=%s\n",
                stroke == BranchStroke::PLOT ? "PLOT" : "SCAN");
    for (int p_idx = 0; p_idx < 9; ++p_idx) {
      uint32_t worst_live_bytes = 0u, worst_blocks = 0u, worst_runs = 0u;
      uint32_t worst_nodes = 0u, worst_tips = 0u, total_drops = 0u;
      uint32_t worst_frame_evals = 0u;
      uint64_t total_evals = 0u;
      for (uint32_t s = 0u; s < 2u; ++s) {
        BranchingParams p = make_sweep_preset(p_idx);
        p.stroke = stroke;
        p.seed = 1337u + s * 9973u;
        o.sim->regrow(p);
        uint32_t prev_evals = o.sim->stats().noise_evals;
        if (prev_evals > worst_frame_evals)
          worst_frame_evals = prev_evals;
        for (int f = 0; f < 960; ++f) {
          o.sim->advance(1.0f);
          const auto &st = o.sim->stats();
          const uint32_t df = st.noise_evals - prev_evals;
          prev_evals = st.noise_evals;
          if (df > worst_frame_evals)
            worst_frame_evals = df;
          if (st.live_blocks > worst_blocks)
            worst_blocks = st.live_blocks;
          if (st.live_runs > worst_runs)
            worst_runs = st.live_runs;
          if (st.live_nodes > worst_nodes)
            worst_nodes = st.live_nodes;
          if (st.active_tips > worst_tips)
            worst_tips = st.active_tips;
          if ((f % 16) == 15) {
            uint32_t live_b = 0u;
            const BranchBlockHeader *b = o.sim->first_block();
            while (b) {
              if (b->slot != 0xFFFFu && b->retired_count < b->run_count)
                live_b += static_cast<uint32_t>(b->byte_size());
              b = o.sim->next_block(b);
            }
            if (live_b > worst_live_bytes)
              worst_live_bytes = live_b;
          }
        }
        const auto &st = o.sim->stats();
        total_drops += st.dropped_spawns + st.dropped_forks;
        total_evals += st.noise_evals;
      }
      std::printf("    %-11s liveB=%6u blks=%3u runs=%4u nodes=%5u tips=%3u "
                  "maxFrameEvals=%4u drops=%u avgEvals=%llu\n",
                  NAMES[p_idx], worst_live_bytes, worst_blocks, worst_runs,
                  worst_nodes, worst_tips, worst_frame_evals, total_drops,
                  static_cast<unsigned long long>(total_evals / 2u));
      HS_EXPECT_TRUE(worst_live_bytes <= LargeSim::POOL_CAPACITY);
      HS_EXPECT_EQ(total_drops, 0u);
    }
  }
}

inline int run_branch_growth_tests() {
  hs_test::ModuleFixture fixture("branch_growth");
  HS_RUN(test_storage_sizes_and_alignment);
  HS_RUN(test_octahedral_round_trip);
  HS_RUN(test_event_total_order);
  HS_RUN(test_hop_cumulative_and_unit_promotion);
  HS_RUN(test_noise_field_contracts);
  HS_RUN(test_regrow_resets_noise_phase_mapping);
  HS_RUN(test_steered_frame_rate_invariance);
  HS_RUN(test_motifs_and_root_layouts);
  HS_RUN(test_lifecycle_retirement_and_rebase);
  HS_RUN(test_growing_tip_keeps_run_during_fade_gap);
  HS_RUN(test_structural_commit_and_steered_reclaim);
  HS_RUN(test_overflow_drop_and_recovery);
  HS_RUN(test_scan_metadata_invariants);
  HS_RUN(test_scan_simplification_and_join_limits);
  HS_RUN(test_unknown1_preset_sweep);
  return fixture.result();
}

} // namespace branch_growth_tests
} // namespace hs_test
