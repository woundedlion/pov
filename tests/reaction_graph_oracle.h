/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Brute-force nearest-node oracle for reaction-graph lookups.
 */
#pragma once

#include "core/spatial/reaction_graph.h"
#include "tests/vec_test_util.h"

namespace hs_test {

/** @brief Brute-force nearest reaction node by squared chord distance.
 * @param q Query direction.
 * @return Index of the nearest reaction node. */
inline int nearest_node(const math::Vector &q) {
  return static_cast<int>(
      nearest_point(q, ReactionGraph::node_positions).index);
}

} // namespace hs_test
