/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Brute-force nearest-node oracle for reaction-graph lookups.
 */
#pragma once

#include "core/spatial/reaction_graph.h"

namespace hs_test {

/** @brief Brute-force nearest reaction node by squared chord distance.
 * @param q Query direction.
 * @return Index of the nearest reaction node. */
inline int nearest_node(const math::Vector &q) {
  int best = 0;
  float best_distance =
      math::distance_squared(q, ReactionGraph::node_positions[0]);
  for (int i = 1; i < ReactionGraph::RD_N; ++i) {
    const float distance =
        math::distance_squared(q, ReactionGraph::node_positions[i]);
    if (distance < best_distance) {
      best_distance = distance;
      best = i;
    }
  }
  return best;
}

} // namespace hs_test
