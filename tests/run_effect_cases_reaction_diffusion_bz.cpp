/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Reaction diffusion bz test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/reaction_diffusion_bz.h"

namespace hs_test::effects_tests {

void run_reaction_diffusion_bz_cases() {
  HS_RUN(run_case, test_bz_q16_roundtrip);
  HS_RUN(run_case, test_bz_ordered_neighbors);
  HS_RUN(run_case, test_bz_advance_species_signs_and_clamp);
  HS_RUN(run_case, test_bz_perturb_state_draw_count_pinned);
  HS_RUN(run_case, test_bz_authored_palette);
  HS_RUN(run_case, test_bz_min_diffusion_step_survives_quantization);
  HS_RUN(run_case, test_bz_perturb_state_saturates_and_nudges);
  HS_RUN(run_case, test_bz_perturb_scales_with_timestep);
  HS_RUN(run_case, test_bz_substep_diffuses);
  HS_RUN(run_case, test_bz_substep_predator_wiring);
  HS_RUN(run_case, test_bz_raster_matches_reference);
  HS_RUN(run_case, test_bz_render_center_matches_reference);
  HS_RUN(run_case, test_bz_untimed_band_matches_full_render);
  HS_RUN(run_case, test_bz_slabs_shade_the_field_after_their_substep);
  HS_RUN(run_case, test_bz_segmented_slabs_match_full_frame);
  HS_RUN(run_case, test_bz_lattice_basis_matches_rotated_lattice);
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the reaction diffusion bz effect cases.
 * @return Module failure count. */
int run_reaction_diffusion_bz_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_reaction_diffusion_bz_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
