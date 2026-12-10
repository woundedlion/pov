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

/** @brief Hankin sweeps preserve connectivity and outward face winding. */
inline void test_hankin_sweep_on_islamic_seeds_holds_topology() {
  constexpr int SAMPLES = 257;
  check_step_leg_sweep(
      "hankin-sweep", HANKIN_SWEEP_SITES, SAMPLES, Animation::OpLeg::THETA_EPS,
      [](const PolyMesh &seed, Arena &a, Arena &b, float angle) {
        PolyMesh out = MeshOps::hankin(seed, a, b, angle);
        int inward_or_flat = 0;
        size_t offset = 0;
        for (uint8_t count : out.face_counts) {
          const auto normal = face_newell_normal(out, offset, count);
          const auto centroid = face_centroid_pos(out, offset, count);
          const float signed_area = math::dot(normal, centroid);
          if (!(signed_area > 1e-6f))
            ++inward_or_flat;
          offset += count;
        }
        HS_EXPECT_EQ(inward_or_flat, 0);
        return out;
      },
      hankin_op_counts);
}

} // namespace hs_test::conway_morph_tests
