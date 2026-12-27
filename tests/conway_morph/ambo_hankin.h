/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "tests/conway_morph/fixture.h"
#include "tests/conway_morph/recipe_steps.h"

namespace hs_test::conway_morph_tests {

// ---------------------------------------------------------------------------
// Ambo-on-hankin probe: ambo legs on hankin meshes keep their face counts and
// manifold topology across the sweep.
// ---------------------------------------------------------------------------

/**
 * @brief Builds a truncate sweep site for a recipe's ambo step.
 * @tparam RECIPE Recipe containing the step.
 * @tparam OCCURRENCE Zero-based index among the recipe's ambo steps.
 * @param name Diagnostic label.
 * @return Recipe prefix and pinch arrival parameter.
 */
template <const Solids::Recipe &RECIPE, size_t OCCURRENCE>
inline constexpr StepLegSite ambo_leg_site(const char *name) {
  return {name, recipe_step_seed<RECIPE, Solids::Op::AMBO, OCCURRENCE>,
          ConwayGraph::T_TRUNCATE_PINCH_LOWER};
}

inline constexpr StepLegSite HANKIN_AMBO_SITES[] = {
    ambo_leg_site<Solids::DODECAHEDRON_HK62_AMBO_HK62_RECIPE, 0>(
        "dodecahedron_hk62"),
    ambo_leg_site<Solids::DODECAHEDRON_HK72_AMBO_DUAL_HK20_RECIPE, 0>(
        "dodecahedron_hk72"),
    ambo_leg_site<Solids::DODECAHEDRON_HK35_AMBO_HK62_AMBO_RELAX_HK42_RECIPE,
                  0>("dodecahedron_hk35"),
    ambo_leg_site<Solids::DODECAHEDRON_HK35_AMBO_HK62_AMBO_RELAX_HK42_RECIPE,
                  1>("dodecahedron_hk35_ambo_hk62"),
    ambo_leg_site<Solids::DODECAHEDRON_HK54_AMBO_HK72_RECIPE, 0>(
        "dodecahedron_hk54"),
    ambo_leg_site<Solids::OCTAHEDRON_HK17_AMBO_HK73_RECIPE, 0>(
        "octahedron_hk17"),
    ambo_leg_site<Solids::OCTAHEDRON_HK34_AMBO_HK72_RECIPE, 0>(
        "octahedron_hk34"),
    ambo_leg_site<Solids::RHOMBICUBOCTAHEDRON_HK63_AMBO_HK63_RECIPE, 0>(
        "rhombicuboctahedron_hk63"),
    ambo_leg_site<Solids::TRUNCATED_ICOSAHEDRON_HK54_AMBO_HK72_RECIPE, 0>(
        "truncatedIcosahedron_hk54"),
    ambo_leg_site<Solids::ICOSAHEDRON_TRUNCATE25_HK60_AMBO_RELAX100_HK60_RECIPE,
                  0>("icosahedron_truncate25_hk60"),
};

/** @brief Sweeps truncate legs on the ambo-on-hankin recipe seeds. */
inline void test_ambo_leg_on_hankin_seed_holds_topology() {
  check_step_leg_sweep(StepLegKind::TRUNCATE, HANKIN_AMBO_SITES);
}

} // namespace hs_test::conway_morph_tests
