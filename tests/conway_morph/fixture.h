/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Shared arenas, recipe leg access and classification for Conway morph cases. */
#pragma once

#include "core/animation/recipe_build.h"
#include "core/color/baked_palette.h"
#include "core/memory.h"
#include "core/mesh/conway_graph.h"
#include "core/mesh/mesh.h"
#include "tests/conway_test_util.h"

#include <cstddef>
#include <cstdint>
#include <set>

namespace hs_test::conway_morph_tests {

inline uint8_t morph_target_buf[256 * 1024]; /**< Op output arena. */
inline uint8_t morph_temp_buf[256 * 1024];   /**< Op scratch arena. */
inline uint8_t morph_aux_buf[256 * 1024];    /**< Seed / second-result arena. */
inline uint8_t morph_persist_buf[64 * 1024]; /**< Persistent-seed arena. */
inline uint8_t morph_bank_buf[64 * 1024];    /**< Baked palette LUT arena. */

/** @brief Production recipe leg timings and builders. */
struct RecipeLegLengths : Animation::RecipeBuild<RecipeLegLengths, 1, 1> {
  using Animation::RecipeBuild<RecipeLegLengths, 1, 1>::SWEEP_LEG_FRAMES;
  using Animation::RecipeBuild<RecipeLegLengths, 1, 1>::RELAX_LEG_FRAMES;
  using Animation::RecipeBuild<RecipeLegLengths, 1, 1>::leg_frames;
  using Animation::RecipeBuild<RecipeLegLengths, 1, 1>::clean_endpoint;
  using Animation::RecipeBuild<RecipeLegLengths, 1, 1>::make_build_leg;
};

using ConwayGraph::T_EPS;

/**
 * @brief Classifies a mesh's faces by topology on the global scratch arenas.
 * @tparam M Mesh type accepted by MeshOps::classify_faces_by_topology.
 * @param mesh Mesh to classify.
 * @param target Arena receiving the per-face topology classes.
 */
template <typename M> inline void classify_in_scratch(M &mesh, Arena &target) {
  MeshOps::classify_faces_by_topology(mesh, scratch_arena_a, scratch_arena_b,
                                      target);
}

/**
 * @brief Counts the distinct topology classes of a face range.
 * @param topology Class of each face.
 * @param first First face counted.
 * @param last One past the last face counted.
 * @return Number of distinct classes.
 */
inline int distinct_class_count(const uint16_t *topology, size_t first,
                                size_t last) {
  return static_cast<int>(
      std::set<uint16_t>(topology + first, topology + last).size());
}

/**
 * @brief Compares both ramps' full color and opacity tables.
 * @param got Ramp under test.
 * @param want Expected ramp.
 * @return True when every entry matches exactly.
 */
inline bool ramp_matches(const BakedPalette &got, const BakedPalette &want) {
  return got.same_entries(want);
}

} // namespace hs_test::conway_morph_tests
