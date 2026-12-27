/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 *
 * Conway morph operators, OpLeg transitions, recipe chains, and walk policies.
 */
#pragma once

#include "tests/test_fixture.h"
#include "tests/test_harness.h"
#include "core/animation/animation.h"
#include "core/mesh/mesh.h"

#include "tests/conway_morph/fixture.h"
#include "tests/conway_morph/seeds.h"
#include "tests/conway_morph/oracles.h"
#include "tests/conway_morph/settle.h"
#include "tests/conway_morph/bridge.h"
#include "tests/conway_morph/jitterbug.h"
#include "tests/conway_morph/clean_swap.h"
#include "tests/conway_morph/endpoints.h"
#include "tests/conway_morph/topology.h"
#include "tests/conway_morph/scratch_budget.h"
#include "tests/conway_morph/walk.h"
#include "tests/conway_morph/ordered_tour.h"
#include "tests/conway_morph/recipe_steps.h"
#include "tests/conway_morph/ambo_hankin.h"
#include "tests/conway_morph/hankin.h"
#include "tests/conway_morph/hankin_stability.h"
#include "tests/conway_morph/medial.h"
#include "tests/conway_morph/recipe_replay.h"
#include "tests/conway_morph/reconcile.h"

namespace hs_test {
namespace conway_morph_tests {

template <typename Mesh>
concept BorrowableSweepSeed = requires(Mesh &&mesh) {
  Animation::OpLeg::SweepSeed::borrow(std::forward<Mesh>(mesh));
};

static_assert(std::is_constructible_v<Animation::OpLeg::SweepSeed, PolyMesh &>);
static_assert(
    !std::is_constructible_v<Animation::OpLeg::SweepSeed, PolyMesh &&>);
static_assert(
    !std::is_constructible_v<Animation::OpLeg::SweepSeed, const PolyMesh &&>);
static_assert(BorrowableSweepSeed<PolyMesh &>);
static_assert(BorrowableSweepSeed<const PolyMesh &>);
static_assert(!BorrowableSweepSeed<PolyMesh>);
static_assert(!BorrowableSweepSeed<const PolyMesh>);

/**
 * @brief Runs the Conway morph, OpLeg, recipe-chain and walk-policy tests.
 * @return The module's failure count.
 */
inline int run_conway_morph_tests() {
  hs_test::ModuleFixture fixture("conway_morph");

  HS_RUN(test_partial_bookend_classification);
  HS_RUN(test_empty_bridge_clone);
  HS_RUN(test_prepared_bridge);

  HS_RUN(test_edge_endpoints_match_registry);
  HS_RUN(test_edge_sweeps_hold_topology);
  HS_RUN(test_edge_op_compile_fits_scratch_budget);

  HS_RUN(test_relax_is_vertex_order_identity);
  HS_RUN(test_position_legs_preserve_face_palettes);

  HS_RUN(test_snub_bridge_icosahedron_classifies_like_registry);
  HS_RUN(test_ambo_tetrahedron_is_regular_octahedron);
  HS_RUN(test_mesh_geometry_rejects_duplicate_face);

  HS_RUN(test_jitterbug_icosa_point_is_regular);
  HS_RUN(test_jitterbug_octa_end_covers_octahedron);

  HS_RUN(test_truncate_near_half_merges_onto_ambo);
  HS_RUN(test_ops_at_t_eps_primary_faces_match_seed);

  HS_RUN(test_ambo_leg_on_hankin_seed_holds_topology);
  HS_RUN(test_hankin_sweep_on_islamic_seeds_holds_topology);
  HS_RUN(test_hankin_sweep_vertex_stability);
  HS_RUN(test_opleg_hankin_sweep_smoke);

  HS_RUN(test_truncate_leg_on_recipe_seeds_holds_topology);
  HS_RUN(test_snub_leg_on_recipe_seeds_holds_topology);
  HS_RUN(test_relax_recipe_seeds_preserve_vertex_order);
  HS_RUN(test_medial_dual_bridge_wellformed);
  HS_RUN(test_medial_face_area_is_zero_on_collapsed_faces);
  HS_RUN(test_opleg_medial_leg_smoke);
  HS_RUN(test_opleg_dual_bridge_seam_correspondence);
  HS_RUN(test_opleg_step_leg_smoke);
  HS_RUN(test_opleg_step_paused_holds_frame);
  HS_RUN(test_opleg_step_leg_overshooting_easing);
  HS_RUN(test_opleg_dual_swap_inherits_nearest_palette);
  HS_RUN(test_opleg_gated_swap_smoke);
  HS_RUN(test_recipe_step_morphable_boundaries);

  HS_RUN(test_relax_source_hash_separates_bevel_inputs);
  HS_RUN(test_recipe_chain_build_replay);
  HS_RUN(test_reconcile_bijection_wellposed);

  HS_RUN(test_walk_hops_metric);
  HS_RUN(test_walk_routes_are_shortest);
  HS_RUN(test_walk_route_tie_break_varies);
  HS_RUN(test_walk_policy_coverage_and_balance);
  HS_RUN(test_ordered_tour_full_coverage_and_wrap);

  return fixture.result();
}

} // namespace conway_morph_tests
} // namespace hs_test
