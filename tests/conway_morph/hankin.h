/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

#include "tests/conway_morph/recipe_steps.h"

namespace hs_test::conway_morph_tests {

// ---------------------------------------------------------------------------
// MeshOps::hankin topology probe over sampled recipe prefixes.
// ---------------------------------------------------------------------------

/**
 * @brief Builds a sweep site for one recipe's Hankin step.
 * @tparam RECIPE Recipe containing the step.
 * @tparam OCCURRENCE Zero-based index among the recipe's Hankin steps.
 * @param name Diagnostic label.
 * @return Site with the recipe prefix and its arrival angle.
 */
template <const Solids::Recipe &RECIPE, size_t OCCURRENCE>
inline constexpr StepLegSite hankin_sweep_site(const char *name) {
  size_t occurrence = 0;
  for (size_t i = 0; i < RECIPE.count; ++i)
    if (RECIPE.steps[i].op == Solids::Op::HANKIN && occurrence++ == OCCURRENCE)
      return {name, recipe_step_seed<RECIPE, Solids::Op::HANKIN, OCCURRENCE>,
              RECIPE.steps[i].param};
  throw "hankin_sweep_site: recipe has no matching HANKIN step";
}

inline constexpr StepLegSite HANKIN_SWEEP_SITES[] = {
    hankin_sweep_site<Solids::DODECAHEDRON_HK62_AMBO_HK62_RECIPE, 0>(
        "dodecahedron"),
    hankin_sweep_site<Solids::DODECAHEDRON_HK62_AMBO_HK62_RECIPE, 1>(
        "dodecahedron_hk62_ambo"),
    hankin_sweep_site<Solids::OCTAHEDRON_HK17_AMBO_HK73_RECIPE, 0>(
        "octahedron"),
    hankin_sweep_site<Solids::OCTAHEDRON_HK17_AMBO_HK73_RECIPE, 1>(
        "octahedron_hk17_ambo"),
};

/**
 * @brief Checks topology over the sampled dodecahedron, dodecahedron_hk62_ambo,
 *        octahedron and octahedron_hk17_ambo prefixes.
 * @details Asserts constant raw and compiled face counts, two-face edge incidence
 *        and Euler characteristic 2 from THETA_EPS to each arrival angle.
 */
inline void test_hankin_sweep_on_islamic_seeds_holds_topology() {
  constexpr int SAMPLES = 17;
  check_step_leg_sweep(
      "hankin-sweep", HANKIN_SWEEP_SITES, SAMPLES, Animation::OpLeg::THETA_EPS,
      [](const PolyMesh &seed, Arena &a, Arena &b, float angle) {
        return MeshOps::hankin(seed, a, b, angle);
      },
      hankin_op_counts);
}

} // namespace hs_test::conway_morph_tests
