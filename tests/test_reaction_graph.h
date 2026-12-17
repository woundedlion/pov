/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Integrity tests for core/spatial/reaction_graph.{h,cpp}.
 */
#pragma once

#include <cmath>
#include <cstdio>

#include "core/spatial/excitable_field.h"
#include "core/spatial/reaction_graph.h"
#include "tests/vec_test_util.h"
#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "tests/reaction_graph_oracle.h"

namespace hs_test {
namespace reaction_graph_tests {

using ReactionGraph::RD_N;
using ReactionGraph::RD_K;
using ReactionGraph::D_AVG;
using ReactionGraph::neighbors;
using ReactionGraph::node;

/**
 * @brief Upper bound on chord^2 from a node to any listed neighbor.
 */
constexpr float MAX_NEIGHBOR_CHORD2 = 0.008f;

// ---------------------------------------------------------------------------
// node() generator
// ---------------------------------------------------------------------------

/** @brief Compares generated flash positions with their analytic reference. */
inline void test_generated_node_positions() {
  for (int i = 0; i < RD_N; ++i) {
    const math::Vector expected = node(i);
    const math::Vector actual = ReactionGraph::node_positions[i];
    HS_EXPECT_NEAR(actual.x, expected.x, 1e-7f);
    HS_EXPECT_NEAR(actual.y, expected.y, 1e-7f);
    HS_EXPECT_NEAR(actual.z, expected.z, 1e-7f);
  }
}

/**
 * @brief Verifies node() places every lattice point on the unit sphere with
 *        the endpoints at the poles.
 */
inline void test_nodes_on_unit_sphere() {
  float worst_deviation = 0.0f;
  for (int i = 0; i < RD_N; ++i) {
    worst_deviation = hs_test::fold_worst(worst_deviation,
                                          std::fabs(node(i).length() - 1.0f));
  }
  HS_EXPECT_LT(worst_deviation, 1e-3f);
  HS_EXPECT_GT(node(0).y, 0.999f);
  HS_EXPECT_LT(node(RD_N - 1).y, -0.999f);
}

/**
 * @brief Verifies the lattice walks strictly southward with no coincident neighbors.
 */
inline void test_node_ordered_and_distinct() {
  math::Vector prev = node(0);
  HS_EXPECT_TRUE(finite_vec(prev));
  int out_of_order = 0;
  int coincident = 0;
  for (int i = 0; i < RD_N - 1; ++i) {
    math::Vector next = node(i + 1);
    HS_EXPECT_TRUE(finite_vec(next));
    // y = 1 - 2i/(RD_N-1): index order is the north-to-south sweep order.
    out_of_order += next.y >= prev.y;
    coincident += math::distance_squared(prev, next) <= 0.0f;
    prev = next;
  }
  HS_EXPECT_EQ(out_of_order, 0);
  HS_EXPECT_EQ(coincident, 0);
}

/**
 * @brief Pins the frozen D_AVG literal to its analytic value sqrt(4π / RD_N).
 */
inline void test_d_avg_matches_rd_n() {
  float expected = static_cast<float>(std::sqrt(4.0 * PI / RD_N));
  HS_EXPECT_NEAR(D_AVG, expected, 1e-6f);
}

/** @brief Expands every run and compares all ordered slots to the K-NN table. */
inline void test_neighbor_runs_match_table() {
  ReactionGraph::validate_neighbor_runs();
  static_assert(sizeof(ReactionGraph::NeighborRun) == 2 * (RD_K + 1));
  HS_EXPECT_GT(ReactionGraph::NEIGHBOR_RUN_COUNT, 0u);
  HS_EXPECT_LE(ReactionGraph::NEIGHBOR_RUN_COUNT, static_cast<unsigned>(RD_N));
  HS_EXPECT_LE(ReactionGraph::NEIGHBOR_RUN_COUNT, 256u);
  static_assert(sizeof(ReactionGraph::neighbor_run_index) == RD_N);
  int start = 0;
  int first_bad_slot = -1;
  for (unsigned r = 0; r < ReactionGraph::NEIGHBOR_RUN_COUNT; ++r) {
    const auto &run = ReactionGraph::neighbor_runs[r];
    HS_EXPECT_GT(run.end, start);
    HS_EXPECT_LE(run.end, RD_N);
    if (run.end <= start || run.end > RD_N)
      return;
    for (int i = start; i < run.end; ++i) {
      HS_EXPECT_EQ(ReactionGraph::neighbor_run_index[i], r);
      for (int k = 0; k < RD_K; ++k)
        if (i + run.delta[k] != neighbors[i][k] && first_bad_slot < 0)
          first_bad_slot = i * RD_K + k;
    }
    start = run.end;
  }
  HS_EXPECT_EQ(start, RD_N);
  HS_EXPECT_EQ(first_bad_slot, -1);
}

// ---------------------------------------------------------------------------
// Table structural invariants
//
// Each case walks all RD_N*RD_K slots and captures the first offending slot.
// ---------------------------------------------------------------------------

/**
 * @brief Verifies every table entry is a valid node index.
 * @details The table has no vacant-slot sentinel.
 */
inline void test_indices_in_range() {
  int first_bad_slot = -1;
  for (int i = 0; i < RD_N; ++i)
    for (int k = 0; k < RD_K; ++k) {
      const int16_t ni = neighbors[i][k];
      if (!(ni >= 0 && ni < RD_N) && first_bad_slot < 0)
        first_bad_slot = i * RD_K + k;
    }
  HS_EXPECT_EQ(first_bad_slot, -1);
}

/**
 * @brief Verifies no node lists itself as a neighbor.
 */
inline void test_no_self_loops() {
  int first_self_slot = -1;
  for (int i = 0; i < RD_N; ++i)
    for (int k = 0; k < RD_K; ++k)
      if (neighbors[i][k] == i && first_self_slot < 0)
        first_self_slot = i * RD_K + k;
  HS_EXPECT_EQ(first_self_slot, -1);
}

/**
 * @brief Verifies each neighbor index appears at most once per row.
 */
inline void test_no_duplicate_neighbors_in_row() {
  int first_duplicate_slot = -1;
  for (int i = 0; i < RD_N; ++i)
    for (int k = 0; k < RD_K; ++k) {
      int16_t a = neighbors[i][k];
      HS_EXPECT_TRUE(a >= 0 && a < RD_N);
      if (a < 0 || a >= RD_N)
        return;
      for (int j = k + 1; j < RD_K; ++j)
        if (neighbors[i][j] == a && first_duplicate_slot < 0)
          first_duplicate_slot = i * RD_K + j;
    }
  HS_EXPECT_EQ(first_duplicate_slot, -1);
}

// ---------------------------------------------------------------------------
// Geometric sanity: listed neighbors must actually be nearby
// ---------------------------------------------------------------------------

/**
 * @brief Verifies every listed neighbor is geometrically nearby its node.
 */
inline void test_neighbors_are_local() {
  int first_far_slot = -1;
  for (int i = 0; i < RD_N; ++i) {
    math::Vector p = node(i);
    for (int k = 0; k < RD_K; ++k) {
      int16_t ni = neighbors[i][k];
      HS_EXPECT_TRUE(ni >= 0 && ni < RD_N);
      if (ni < 0 || ni >= RD_N)
        return;
      const float distance = math::distance_squared(p, node(ni));
      if ((!std::isfinite(distance) || distance > MAX_NEIGHBOR_CHORD2) &&
          first_far_slot < 0)
        first_far_slot = i * RD_K + k;
    }
  }
  HS_EXPECT_EQ(first_far_slot, -1);
}

/**
 * @brief Verifies sampled rows are the true RD_K nearest neighbors of node().
 * @details The oracle ranks `node()` values by (float chord^2, index).
 *          Near ties can differ in the double-precision generator.
 */
inline void test_neighbors_match_brute_force_knn() {
  constexpr int STRIDE = 37;
  int first_bad_row = -1;
  for (int i = 0; i < RD_N; i += STRIDE) {
    const math::Vector p = node(i);
    float best2[RD_K];
    int best[RD_K];
    int filled = 0;
    for (int j = 0; j < RD_N; ++j) {
      if (j == i)
        continue;
      const float d2 = math::distance_squared(p, node(j));
      if (filled == RD_K && d2 >= best2[RD_K - 1])
        continue;
      int slot = filled < RD_K ? filled : RD_K - 1;
      while (slot > 0 && d2 < best2[slot - 1]) {
        best2[slot] = best2[slot - 1];
        best[slot] = best[slot - 1];
        --slot;
      }
      best2[slot] = d2;
      best[slot] = j;
      if (filled < RD_K)
        ++filled;
    }
    for (int k = 0; k < RD_K && first_bad_row < 0; ++k)
      if (neighbors[i][k] != best[k]) {
        first_bad_row = i;
        std::printf("  [info] row %d slot %d: table %d, brute force %d\n", i, k,
                    neighbors[i][k], best[k]);
      }
  }
  HS_EXPECT_EQ(first_bad_row, -1);
}

// ---------------------------------------------------------------------------
// Edge reciprocity (gross-corruption tripwire, not a hard symmetry requirement)
// ---------------------------------------------------------------------------

/**
 * @brief Verifies the fraction of reciprocated directed edges stays high.
 * @details Measures what fraction of directed edges i->ni have a return edge
 *          ni->i; a K-NN graph is not exactly symmetric.
 */
inline void test_edge_reciprocity_high() {
  long total = 0, reciprocated = 0;
  for (int i = 0; i < RD_N; ++i) {
    for (int k = 0; k < RD_K; ++k) {
      int16_t ni = neighbors[i][k];
      HS_EXPECT_TRUE(ni >= 0 && ni < RD_N);
      if (ni < 0 || ni >= RD_N)
        return;
      ++total;
      for (int j = 0; j < RD_K; ++j) {
        if (neighbors[ni][j] == i) {
          ++reciprocated;
          break;
        }
      }
    }
  }
  HS_EXPECT_GT(total, 0L);
  float rate = total ? static_cast<float>(reciprocated) / total : 0.0f;
  std::printf("  [info] reaction_graph edge reciprocity: %.1f%%\n",
              rate * 100.0f);
  HS_EXPECT_GT(rate, 0.95f);
}

// ---------------------------------------------------------------------------
// CubemapLUT round-trip
// ---------------------------------------------------------------------------

/** @brief Returns the cubemap fixture retained for the test process. */
inline const ReactionGraph::CubemapLUT &built_cubemap_lut() {
  struct Fixture {
    alignas(ReactionGraph::CubemapLUT::Texel)
        uint8_t buffer[ReactionGraph::CubemapLUT::BYTES];
    Arena arena;
    ReactionGraph::CubemapLUT lut;
    Fixture() : arena(buffer, sizeof(buffer)) { lut.build(arena); }
  };
  static Fixture fixture;
  return fixture.lut;
}

/** @brief Checks directed membership in a node's neighbor list. */
inline bool is_adjacent(int from, int to) {
  for (int k = 0; k < RD_K; ++k)
    if (neighbors[from][k] == to)
      return true;
  return false;
}

/** @brief Match class against the exact nearest node. */
enum class LookupClass { EXACT, NEIGHBOR, MISS };

/** @brief Classifies a cubemap hit against an oracle node and its neighbors.
 * @param best Oracle node.
 * @param found Node returned by the lookup.
 * @return The relationship to the oracle node. */
inline LookupClass classify_lookup(int best, int found) {
  if (found == best)
    return LookupClass::EXACT;
  if (is_adjacent(best, found))
    return LookupClass::NEIGHBOR;
  return LookupClass::MISS;
}

/** @brief Counts lookup matches by class. */
struct LookupTally {
  int exact = 0; ///< Matches to the oracle node.
  int near = 0;  ///< Matches to a direct neighbor.
  int miss = 0;  ///< Matches outside the oracle node and its neighbors.

  /** @brief Counts one classified lookup.
   * @param classification Relationship to the oracle node. */
  void add(LookupClass classification) {
    switch (classification) {
    case LookupClass::EXACT:
      ++exact;
      break;
    case LookupClass::NEIGHBOR:
      ++near;
      break;
    case LookupClass::MISS:
      ++miss;
      break;
    }
  }

  /** @brief Reports counts for a lookup fixture.
   * @param label Name of the fixture. */
  void print(const char *label) const {
    std::printf("  [info] cubemap %s: %d exact, %d neighbor, %d miss / %d\n",
                label, exact, near, miss, exact + near + miss);
  }
};

/**
 * @brief Every 23rd lattice node's direction maps back to that node or a
 *        direct neighbor.
 * @details Cubemap texel quantization can land one cell over.
 */
inline void test_cubemap_lut_roundtrip() {
  const auto &lut = built_cubemap_lut();

  LookupTally tally;
  for (int i = 0; i < RD_N; i += 23)
    tally.add(classify_lookup(i, lut.lookup(node(i))));
  tally.print("roundtrip");
  HS_EXPECT_GT(tally.exact, tally.near);
  HS_EXPECT_EQ(tally.miss, 0);
}

/**
 * @brief Verifies lookup() on off-lattice query directions against a brute-force
 *        nearest-node oracle.
 * @details Allows one neighbor of error.
 */
inline void test_cubemap_lut_offlattice() {
  const auto &lut = built_cubemap_lut();

  hs::Pcg32 rng(20240607u);
  const int SAMPLES = 400;
  LookupTally tally;
  for (int s = 0; s < SAMPLES; ++s) {
    // Reject near-origin draws that normalize unstably.
    math::Vector q;
    float len2;
    do {
      const float x = rand_uniform(rng, -1.0f, 1.0f);
      const float y = rand_uniform(rng, -1.0f, 1.0f);
      const float z = rand_uniform(rng, -1.0f, 1.0f);
      q = math::Vector(x, y, z);
      len2 = q.x * q.x + q.y * q.y + q.z * q.z;
    } while (len2 < 0.01f);
    q = q.normalized();

    tally.add(classify_lookup(nearest_node(q), lut.lookup(q)));
  }
  tally.print("off-lattice");
  HS_EXPECT_GT(tally.exact, tally.near);
  HS_EXPECT_EQ(tally.miss, 0);
}

/**
 * @brief Checks equatorial cubemap lookups against a brute-force oracle.
 * @details Equatorial lookup quantization permits at most 12 probes outside the
 * oracle node and its direct neighbors among 720 fixed queries.
 */
inline void test_cubemap_lut_equatorial() {
  const auto &lut = built_cubemap_lut();

  const int LONGITUDES = 720;
  LookupTally tally;
  for (int j = 0; j < LONGITUDES; ++j) {
    float lon = (j + 0.5f) / LONGITUDES * 2.0f * static_cast<float>(PI);
    float y = (j & 1) ? 1e-4f : -1e-4f;
    float r = std::sqrt(1.0f - y * y);
    math::Vector q(std::cos(lon) * r, y, std::sin(lon) * r);

    tally.add(classify_lookup(nearest_node(q), lut.lookup(q)));
  }
  tally.print("equatorial");
  HS_EXPECT_GT(tally.exact, tally.near);
  HS_EXPECT_LE(tally.miss, 12);
}

/** @brief Row-coherent seeding matches an independent per-texel hill climb and
 * stays within one neighbour of the nearest node. */
inline void test_cubemap_coherent_seeds() {
  const auto &lut = built_cubemap_lut();
  constexpr int RES = ReactionGraph::CubemapLUT::RES;
  int changed = 0, misses = 0;
  for (int face = 0; face < 6; ++face)
    for (int y = 0; y < RES; ++y)
      for (int x = 0; x < RES; ++x) {
        const float u = (x + 0.5f) / RES * 2.0f - 1.0f;
        const float v = (y + 0.5f) / RES * 2.0f - 1.0f;
        math::Vector q;
        switch (face) {
        case 0:
          q = {1, v, u};
          break;
        case 1:
          q = {-1, v, -u};
          break;
        case 2:
          q = {u, 1, v};
          break;
        case 3:
          q = {u, -1, -v};
          break;
        case 4:
          q = {u, v, 1};
          break;
        default:
          q = {-u, v, -1};
          break;
        }
        q = q.normalized();
        int baseline =
            static_cast<int>(hs::clamp((1.0f - q.y) * 0.5f * (RD_N - 1) + 0.5f,
                                       0.0f, static_cast<float>(RD_N - 1)));
        float distance =
            math::distance_squared(q, ReactionGraph::node_positions[baseline]);
        for (int iter = 0; iter < 64; ++iter) {
          bool improved = false;
          for (int k = 0; k < RD_K; ++k) {
            const int neighbor = neighbors[baseline][k];
            const bool valid = neighbor >= 0 && neighbor < RD_N;
            HS_EXPECT_TRUE(valid);
            if (!valid)
              return;
            const float d = math::distance_squared(
                q, ReactionGraph::node_positions[neighbor]);
            if (d < distance) {
              baseline = neighbor;
              distance = d;
              improved = true;
            }
          }
          if (!improved)
            break;
        }
        const int found =
            lut.lookup(ReactionGraph::CubemapLUT::Projection{face, u, v});
        changed += found != baseline;
        const int nearest = nearest_node(q);
        const bool adjacent = found == nearest || is_adjacent(nearest, found);
        misses += !adjacent;
      }
  std::printf("  [info] coherent cubemap: %d changed, %d misses\n", changed,
              misses);
  HS_EXPECT_EQ(changed, 0);
  HS_EXPECT_EQ(misses, 0);
}

/** @brief Density diffuses one edge before new conductors can fire. */
inline void test_conductive_diffusion() {
  using namespace ReactionGraph;
  ScratchScope scope(persistent_arena);
  ExcitableField field;
  const auto START = persistent_arena.get_offset();
  field.init(persistent_arena);
  HS_EXPECT_EQ(persistent_arena.get_offset() - START, ExcitableField::BYTES);
  HS_EXPECT_EQ(field.density(0), 0);
  field.deposit(0, 700, 1200);
  field.deposit(0, UINT16_MAX, 1200);
  HS_EXPECT_EQ(field.density(0), 1200);
  int draws = 0;
  field.step({0.25f, 0.5f}, {6, 24}, 0, [&](int) {
    ++draws;
    return true;
  });
  HS_EXPECT_EQ(draws, 1);
  for (int i = 0; i < RD_N; ++i) {
    HS_EXPECT_EQ(field.density(i), i == 0 ? 450 : is_adjacent(i, 0) ? 25 : 0);
    HS_EXPECT_EQ(field.excitation(i), i == 0 ? 255 : 0);
  }
  HS_EXPECT_EQ(Diffusion(1, 0).next(0, UINT16_MAX * RD_K), UINT16_MAX);
  HS_EXPECT_EQ(Diffusion(0, 1).next(UINT16_MAX, 0), 0);
}

/** @brief Every node sees the same pre-sweep lattice across delayed writes. */
inline void test_excitable_sweep() {
  using namespace ReactionGraph;
  ScratchScope scope(persistent_arena);
  ExcitableField field;
  field.init(persistent_arena);
  const Diffusion MIX(.73f, .04f);
  const Excitation WAVE(6, 24);
  auto level = [](int i) { return static_cast<uint16_t>(7919 * i + 1); };
  auto spark = [](int i) { return i % 41 == 0; };
  for (int i = 0; i < RD_N; ++i)
    field.deposit(i, level(i), UINT16_MAX);
  field.step({0, 0}, WAVE, 0, spark);
  field.step(MIX, WAVE, 0, [](int) { return false; });
  for (int i = 0; i < RD_N; ++i) {
    uint32_t sum = 0;
    bool firing = false;
    for (int j : neighbors[i]) {
      sum += level(j);
      firing |= level(j) && spark(j);
    }
    HS_EXPECT_EQ(field.density(i), MIX.next(level(i), sum));
    const auto STATE = level(i) && spark(i) ? UINT8_MAX : 0;
    HS_EXPECT_EQ(field.excitation(i), WAVE.next(STATE, level(i) && firing));
  }
}

/** @brief A spark travels one incoming edge per tick through conductors. */
inline void test_excitable_front() {
  using namespace ReactionGraph;
  ScratchScope scope(persistent_arena);
  ExcitableField field;
  field.init(persistent_arena);
  for (int i = 0; i < RD_N; ++i)
    field.deposit(i, i == 1 ? 1 : 2, 2);
  int draws = 0;
  auto spark = [&](int i) {
    ++draws;
    return i == 0;
  };
  field.step({0, 0}, {6, 24}, 1, spark);
  HS_EXPECT_EQ(draws, RD_N - 1);
  HS_EXPECT_EQ(field.excitation(0), 255);
  HS_EXPECT_EQ(field.excitation(1), 0);
  draws = 0;
  field.step({0, 0}, {6, 24}, 1, spark);
  int expected_draws = 0;
  for (int i = 0; i < RD_N; ++i) {
    const bool FIRED = i != 1 && is_adjacent(i, 0);
    expected_draws += i > 1 && !FIRED;
    HS_EXPECT_EQ(field.excitation(i), i == 0 ? 254 : FIRED ? 255 : 0);
  }
  HS_EXPECT_EQ(draws, expected_draws);
}

/** @brief Live recovery edits cannot reactivate a refractory cell. */
inline void test_excitation_recovery() {
  using ReactionGraph::Excitation;
  const Excitation RECOVER(6, 24);
  const Excitation IMMEDIATE(6, 0);
  uint8_t state = RECOVER.next(0, true);
  for (int i = 0; i < 10; ++i) {
    HS_EXPECT_EQ(RECOVER.firing(state), i < 6);
    HS_EXPECT_NEAR(Excitation::pulse(state), 1.0f - 0.1f * i, 1e-6f);
    state = RECOVER.next(state, true);
  }
  for (int i = 0; i < 24; ++i) {
    HS_EXPECT_FALSE(IMMEDIATE.firing(state));
    HS_EXPECT_EQ(Excitation::pulse(state), 0.0f);
    state = IMMEDIATE.next(state, true);
  }
  HS_EXPECT_EQ(state, 0);
  HS_EXPECT_EQ(IMMEDIATE.next(state, true), 255);
}

// ---------------------------------------------------------------------------
// Runner
// ---------------------------------------------------------------------------

/**
 * @brief Runs the full reaction_graph test suite.
 * @return The module's failure count.
 */
inline int run_reaction_graph_tests() {
  hs_test::ModuleFixture fixture("reaction_graph");

  HS_RUN(test_nodes_on_unit_sphere);
  HS_RUN(test_generated_node_positions);
  HS_RUN(test_node_ordered_and_distinct);
  HS_RUN(test_d_avg_matches_rd_n);
  HS_RUN(test_neighbor_runs_match_table);

  HS_RUN(test_indices_in_range);
  HS_RUN(test_no_self_loops);
  HS_RUN(test_no_duplicate_neighbors_in_row);

  HS_RUN(test_neighbors_are_local);
  HS_RUN(test_neighbors_match_brute_force_knn);
  HS_RUN(test_edge_reciprocity_high);

  HS_RUN(test_cubemap_lut_roundtrip);
  HS_RUN(test_cubemap_lut_offlattice);
  HS_RUN(test_cubemap_lut_equatorial);
  HS_RUN(test_cubemap_coherent_seeds);

  HS_RUN(test_conductive_diffusion);
  HS_RUN(test_excitable_sweep);
  HS_RUN(test_excitable_front);
  HS_RUN(test_excitation_recovery);

  return fixture.result();
}

} // namespace reaction_graph_tests
} // namespace hs_test
