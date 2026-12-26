/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
/** @file
 * @brief Effect case entry points shared by suite and focused targets. */
#pragma once

namespace hs_test::effects_tests {

/** @brief Runs the ash cloud effect cases. */
void run_ash_cloud_cases();

/** @brief Runs the comets effect cases. */
void run_comets_cases();

/** @brief Runs the displacement field effect cases. */
void run_displacement_field_cases();

/** @brief Runs the dreamballs effect cases. */
void run_dreamballs_cases();

/** @brief Runs the dynamo effect cases. */
void run_dynamo_cases();

/** @brief Runs the fishbowl effect cases. */
void run_fishbowl_cases();

/** @brief Runs ForkFest effect cases. */
void run_fork_fest_cases();

/** @brief Runs the galaxies effect cases. */
void run_galaxies_cases();

/** @brief Runs the gnomonic stars effect cases. */
void run_gnomonic_stars_cases();

/** @brief Runs the hopf effect cases. */
void run_hopf_cases();

/** @brief Runs the mesh effect cases. */
void run_mesh_effect_cases();

/** @brief Runs the mesh feedback effect cases. */
void run_mesh_feedback_cases();

/** @brief Runs the mobiusrings effect cases. */
void run_mobiusrings_cases();

/** @brief Runs the petal flow effect cases. */
void run_petal_flow_cases();

/** @brief Runs the PlacedRingField effect cases. */
void run_placed_ring_field_cases();

/** @brief Runs the raymarch effect cases. */
void run_raymarch_cases();

/** @brief Runs the reaction diffusion bz effect cases. */
void run_reaction_diffusion_bz_cases();

/** @brief Runs the reaction diffusion gs effect cases. */
void run_reaction_diffusion_gs_cases();

/** @brief Runs the ring spin effect cases. */
void run_ring_spin_cases();

/** @brief Runs the rings effect cases. */
void run_rings_cases();

/** @brief Runs the roster effect cases. */
void run_roster_cases();

/** @brief Runs the shapeshifter effect cases. */
void run_shapeshifter_cases();

/** @brief Runs the spherical harmonics effect cases. */
void run_spherical_harmonics_effect_cases();

/** @brief Runs dark-coverage and measured-ratio seam companions. */
void run_effect_case_mesh_seam_dark_sample_guards();

/** @brief Runs test_hankinsolids_handoff_history with its case context. */
void run_effect_case_hankinsolids_handoff_history();

/** @brief Runs test_hankinsolids_strap_luts_allocate_only_while_blending with its case context. */
void run_effect_case_hankinsolids_strap_luts_allocate_only_while_blending();

/** @brief Runs test_hankinsolids_interlace_motion_is_seam_free with its case context. */
void run_effect_case_hankinsolids_interlace_motion_is_seam_free();

/** @brief Runs test_hankinsolids_seam_copies_are_one_polygon with its case context. */
void run_effect_case_hankinsolids_seam_copies_are_one_polygon();

/** @brief Runs test_hankinsolids_morph_motion_is_seam_free with its case context. */
void run_effect_case_hankinsolids_morph_motion_is_seam_free();

/** @brief Runs test_islamicstars_ripple_motion_is_seam_free with its case context. */
void run_effect_case_islamicstars_ripple_motion_is_seam_free();

/** @brief Runs test_islamicstars_seam_copies_are_one_polygon with its case context. */
void run_effect_case_islamicstars_seam_copies_are_one_polygon();

/** @brief Runs test_islamicstars_playback_motion_is_seam_free with its case context. */
void run_effect_case_islamicstars_playback_motion_is_seam_free();

/** @brief Runs the IslamicStars white-box cases. */
void run_effect_case_islamicstars_cases();

} // namespace hs_test::effects_tests
