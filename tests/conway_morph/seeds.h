/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Seed meshes for Conway morph sweeps. */
#pragma once

#include "core/memory.h"
#include "core/mesh/conway_graph.h"
#include <algorithm>
#include <vector>

namespace hs_test::conway_morph_tests {

/** @brief Distinct simple-registry seeds used by the edge table. */
inline const auto MORPH_SEEDS = [] {
  std::vector<uint8_t> seeds;
  for (const auto &edge : ConwayGraph::EDGES)
    if (std::find(seeds.begin(), seeds.end(), edge.seed_solid) == seeds.end())
      seeds.push_back(edge.seed_solid);
  return seeds;
}();

/**
 * @brief Builds a sweep seed mesh.
 * @param id Simple-registry index.
 * @param target Arena receiving the seed mesh.
 * @param a First generation arena.
 * @param b Second generation arena.
 * @return The seed mesh in `target`.
 */
inline PolyMesh build_morph_seed(uint8_t id, Arena &target, Arena &a,
                                 Arena &b) {
  ScratchScope first(a);
  ScratchScope second(b);
  return Solids::finalize_solid(Solids::simple_registry[id].generate(a, b),
                                target);
}

} // namespace hs_test::conway_morph_tests
