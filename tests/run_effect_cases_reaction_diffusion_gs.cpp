/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Reaction diffusion gs test entry points. */
#include "tests/effects/fixture.h"
#include "tests/effects/case_runners.h"

#include "tests/effects/reaction_diffusion_gs_whitebox.h"
#include "tests/effects/reaction_diffusion_gs.h"

namespace hs_test::effects_tests {

void run_reaction_diffusion_gs_cases() {
  HS_RUN(run_case, test_gs_seed_palettes_and_pigment_transport);
  HS_RUN(run_case, test_gs_sparse_pigment_matches_dense);
  HS_RUN(run_case, test_gs_direct_draw_matches_grid);
  HS_RUN(run_case, test_gs_dot_kernel_matches_squared_distance);
  HS_RUN(run_case, test_gs_shared_cube_projection);
  HS_RUN(run_case, test_gs_shared_noise_palette_modifiers);
  HS_RUN(run_case, test_gs_color_noise_phase_and_scale);
  HS_RUN(run_case, test_gs_noise_bake_matches_reference);
  HS_RUN(run_case, test_gs_reseed_generates_palette);
  HS_RUN(run_case, test_gs_render_certificates_bound_lattice);
  HS_RUN(run_case, test_gs_shared_stencil_error_is_bounded);
  HS_RUN(run_case, test_gs_nearest_pigment_shader_matches_scalar_reference);
  HS_RUN(run_case, test_gs_signed_coverage_and_concentration);
  HS_RUN(run_case, test_gs_support_certificate_matches_display_geometry);
  HS_RUN(run_case, test_gs_nearest_pigment_shader_fidelity);
  HS_RUN(run_case, test_gs_exact_color_path_boundaries);
  HS_RUN(run_case, test_gs_partial_color_palette_rows);
  HS_RUN(run_case, test_gs_reseed_invalidates_shimmer_cache);
  HS_RUN(run_case, test_gs_dissolve_frontier_fades_before_clear);
  HS_RUN(run_case, test_gs_dissolve_keeps_compose);
  HS_RUN(run_case, test_gs_substep_matches_scalar_reference);
  HS_RUN(run_case, test_gs_inplace_frame_matches_jacobi);
  HS_RUN(run_case, test_gs_hot_bits_match_directed_graph);
  HS_RUN(run_case, test_gs_pigment_codec_layout);
  HS_RUN(run_case, test_gs_rest_state_is_fixed_point);
  HS_RUN(run_case, test_gs_substep_signs_and_clamp);
  HS_RUN(run_case, test_gs_reaction_edit_starts_dissolve);
  HS_RUN(run_case, test_gs_stall_hold_starts_dissolve);
  HS_RUN(run_case, test_gs_preset_pause_does_not_hold_lifecycle);
  HS_RUN(run_case, test_gs_dissolve_absorbs_edits_and_stages_reseed);
  HS_RUN(run_case, test_gs_untimed_band_matches_full_render);
  HS_RUN(run_case, test_gs_lattice_basis_matches_rotated_lattice);
  HS_RUN(run_case, test_gs_slabs_shade_the_field_after_their_substep);
  HS_RUN(run_case, test_gs_slab_noise_keeps_the_previous_bake);
  HS_RUN(run_case, test_gs_segmented_slabs_match_full_frame);
  if (effects_full_suite()) {
    HS_RUN(run_case, test_gs_evolution_stays_bounded);
    HS_RUN(run_case, test_gs_reaction_corner_stays_bounded);
    HS_RUN(run_case, test_gs_dissolve_clears_and_reseeds);
    HS_RUN(run_case, test_gs_staged_reseed_matches_synchronous);
  } else {
    report_omitted_full_cases("reaction_diffusion_gs");
  }
}

} // namespace hs_test::effects_tests

namespace hs_test::module_runners {

/** @brief Runs the reaction diffusion gs effect cases.
 * @return Module failure count. */
int run_reaction_diffusion_gs_tests() {
  ModuleFixture fixture("effects");
  effects_tests::run_reaction_diffusion_gs_cases();
  return fixture.result();
}

} // namespace hs_test::module_runners
